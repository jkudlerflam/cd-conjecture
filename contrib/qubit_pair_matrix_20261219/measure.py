"""Read-only pair, chirality, density and one-body correlations on a saved Z2 MPS."""
import hashlib
import json
from pathlib import Path
import sys
from time import monotonic

import numpy as np

SOLVER = Path(__file__).resolve().parents[1] / "typhon_d2_c2_reproduction_20261211"
sys.path.insert(0, str(SOLVER))
import z2mps as Z  # noqa: E402

B, BD, N = Z.BOP, Z.BDOP, Z.NOP
PROBES = ("P2", "P3", "R2", "n", "b")
OPS = ({0: B, 2: B}, {0: B, 3: B}, {0: B, 2: BD}, {0: N}, {0: B})


def step_right(m, i, state, op):
    """Right environment indexed by ket parity, its matrix ordered ket, bra."""
    prev, parity = (None, 0) if state is None else state
    odd = Z.OPPAR(op)
    parity ^= odd
    new = {}
    A = m.A[i]
    for (p, s), ket in A.items():
        sp = s ^ odd
        bra = A.get((p ^ parity, sp))
        weight = op[sp, s]
        if bra is None or not weight:
            continue
        if prev is None:
            part = ket
        elif (p ^ s) not in prev:
            continue
        else:
            part = ket @ prev[p ^ s]
        mat = weight * (part @ bra.conj().T)
        if p in new:
            new[p] += mat
        else:
            new[p] = mat
    return new, parity


def right_probes(m, i):
    b = step_right(m, i, None, B)
    n = step_right(m, i, None, N)
    t2 = step_right(m, i+1, step_right(m, i+2, None, B), Z.I2)
    t3 = step_right(m, i+1, step_right(m, i+2,
                    step_right(m, i+3, None, B), Z.I2), Z.I2)
    t2d = ({p ^ 1: block.conj().T for p, block in t2[0].items()}, 1)
    return (step_right(m, i, t2, B), step_right(m, i, t3, B),
            step_right(m, i, t2d, B), n, b)


def build_left(m, i):
    out = []
    for ops in OPS:
        state = Z._start_env(m, i)
        for d in range(4):
            state = Z._transfer(m, i+d, *state, ops.get(d))
        out.append(state)
    return out


def traces(left, right):
    """Return raw <left^dag right> and <left right> without an adjoint scan."""
    a, q = left
    b, r = right
    if q != r:
        return 0., 0.
    normal, anomalous = 0j, 0j
    for p, x in a.items():
        if p ^ q in b:
            normal += np.vdot(x, b[p ^ q])
        if p in b:
            anomalous += np.einsum("ij,ji->", x, b[p])
    return normal, anomalous


def matrix(m, anchors, verbose=True):
    t0 = monotonic()
    L = m.L
    n = len(PROBES)
    means = np.zeros((L-3, n), complex)
    connected = np.zeros((len(anchors), L-3, n, n, 2), complex)
    act = {}
    for j in range(L - 3):
        right = right_probes(m, j)
        for a, (blocks, parity) in enumerate(right):
            if not parity:
                means[j, a] = sum(np.dot(m.lam[j][p]**2, np.diag(y))
                                  for p, y in blocks.items())
        if j-4 in anchors:
            act[j-4] = build_left(m, j-4)
        for k, i in enumerate(anchors):
            if i not in act:
                continue
            for a, left in enumerate(act[i]):
                for b, probe in enumerate(right):
                    normal, anomalous = traces(left, probe)
                    connected[k, j, a, b] = (
                        normal - means[i, a].conjugate()*means[j, b],
                        anomalous - means[i, a]*means[j, b])
            if j < L-4:
                act[i] = [Z._transfer(m, j, *left) for left in act[i]]
        if verbose and j % 16 == 0:
            print(f"right site {j} / {L-4}, elapsed {monotonic()-t0:.1f}s", flush=True)
    return means, connected


def crosscheck(rec, anchors, means, connected):
    old = rec["stages"][-1]["corr"]
    worst = 0.
    def read(x, key):
        return np.array(x[key+"_re"]) + 1j * np.array(x[key+"_im"])
    for k, i in enumerate(anchors):
        if "ref"+str(i) not in old:
            continue
        ref = old["ref"+str(i)]
        js = np.array(ref["j"])
        for a, keys in [(0, ("pair2", "quart2")), (1, ("pair3", "quart3")),
                        (4, ("G1", "anom2"))]:
            for h, key in enumerate(keys):
                z = read(ref, key)
                mi = means[i, a] if h else means[i, a].conjugate()
                z -= mi * means[js, a]
                worst = max(worst, max(abs(z - connected[k, js, a, a, h])))
        worst = max(worst, max(abs(np.array(ref["nn_conn"]) - connected[k, js, 3, 3, 1])))
    for a in (0, 1):
        z = read(old, "P1pt_sep"+str(a+2))
        worst = max(worst, max(abs(z[:len(means)] - means[:, a])))
    assert worst < 1e-8, worst
    return float(worst)


def main(plan, tag):
    start = monotonic()
    spec, = [run for run in json.loads(Path(plan).read_text())["runs"]
             if run["tag"] == tag]
    folder = Path.home() / "cd-conjecture/ckpt/d2c2_20261211" / tag
    assert Path(tag).name == tag
    tensor = folder / "mps.npz"
    record = folder / "record.json"
    raw = record.read_bytes()
    rec = json.loads(raw)
    assert rec["status"] == "done" and rec["tag"] == tag
    for key in ("L", "P", "model", "seed"):
        assert rec["run"][key] == spec[key]
    stamp = tensor.stat()
    print("Loading", tag, stamp.st_size, flush=True)
    with tensor.open("rb") as fd:
        digest = hashlib.file_digest(fd, "sha256").hexdigest()
    m, extra = Z.MPS.load(tensor)
    assert (m.L, m.P) == (spec["L"], spec["P"])
    if extra:
        payload = json.loads(extra)
        assert payload["rec"]["tag"] == tag and payload["rec"]["status"] == "done"
        assert payload.get("mid") is None
    assert tensor.stat().st_mtime_ns == stamp.st_mtime_ns and record.read_bytes() == raw
    m.schmidt_form()
    entropy = np.array(m.entropies())
    err = float(np.max(abs(entropy - rec["stages"][-1]["S"])))
    assert err < 1e-8
    anchors = [m.L//8, m.L//8+1, *range(m.L//4, m.L//4+4), 3*m.L//8, 3*m.L//8+1]
    print("Schmidt check", err, "elapsed", monotonic()-start, flush=True)
    means, connected = matrix(m, anchors)
    worst = crosscheck(rec, anchors, means, connected)
    meta = dict(tag=tag, probes=PROBES, run=spec, source_sha256=digest,
                record_sha256=hashlib.sha256(raw).hexdigest(), bytes=stamp.st_size,
                entropy_err=err, correlation_err=worst, timing=monotonic()-start,
                stage={k: rec["stages"][-1][k] for k in
                       ["chi","Sbar6","n_mid","E_check_phys","variance_per_site"]})
    assert np.isfinite(connected).all() and np.isfinite(means).all()
    np.savez_compressed(Path("../results")/(tag + ".npz"),
                        means=means, connected=connected, anchors=anchors,
                        extra=json.dumps(meta), entropy=entropy)
    print("Completed", tag, worst, "elapsed", monotonic()-start, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
