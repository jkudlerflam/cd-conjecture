"""Read-only three-site tensor measurements on the archived phase-1.53 states."""
import csv
import hashlib
from itertools import product
import json
from pathlib import Path
import sys
from time import monotonic

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "qubit_energy_vertex_20261219"))
from vertex import MAT, Z, endpoints, advance, identity, matrix, weight
from measure import step_right

SINGLE = dict(I=MAT["I"], N=Z.NOP, X=MAT["X"], Y=MAT["Y"])
NAMES = ("energy", "flux", "n", "D1", "K1", "D2", "B2", "K2", "difference")


def paulis():
    I, X, Y, P = [MAT[p] for p in "IXYZ"]
    w = np.exp(1.53j)/80
    J = ((1+w.real)/2*np.kron(X, X)+(w.real-1)/2*np.kron(Y, Y)
         +w.imag/2*(np.kron(X, Y)-np.kron(Y, X))+10*np.kron(P, P)
         -19.97589125/2*(np.kron(I, P)+np.kron(P, I)))
    # Shift the vacuum diagonal to zero, leaving all cumulants invariant.
    J = J - J[0, 0]*np.eye(4)
    left, right = np.kron(J, I), np.kron(I, J)

    def word(s):
        a, b, c = [SINGLE[k] for k in s]
        return np.kron(np.kron(a, b), c)

    D1 = (word("XYI")-word("YXI")+word("IXY")-word("IYX"))/4
    K1 = (word("XXI")+word("YYI")+word("IXX")+word("IYY"))/4
    D2 = (word("XIY")-word("YIX"))/2
    B2 = (word("XIX")-word("YIY"))/2
    K2 = (word("XIY")+word("YIX"))/2
    targets = [(left+right)/2, 1j*(left@right-right@left), word("INI"),
               D1, K1, D2, B2, K2, right-left]
    strings = ["".join(t) for t in product(SINGLE, repeat=3)]
    basis = np.stack([word(s).ravel() for s in strings])
    weights = np.linalg.solve(basis.T, np.array(targets).reshape(len(targets), -1).T)
    assert np.max(abs(weights.imag)) < 1e-13
    weights[abs(weights) < 1.e-13] = 0.
    np.testing.assert_allclose(weights.T@basis, np.reshape(targets, (-1, 64)), atol=1.e-13)
    out = {s: row.real for s, row in zip(strings, weights) if np.any(row)}
    assert all((s.count("X")+s.count("Y")) % 2 == 0 for s in out)
    return out


def triple(m, W, verbose=True, chunk=None, save=None, resume=None, source=""):
    """Cache left environments by block. Save only fully processed suffixes."""
    if (save or resume) and not source:
        raise ValueError("source identity required for checkpoints")
    start = monotonic()
    words = paulis()
    lo, left, a = endpoints(m, W, True)
    hi, right, b = endpoints(m, W[:, ::-1], False)
    assert hi >= lo+3
    centres = np.arange(lo+1, hi-1)
    if chunk is None:
        chunk = len(centres)
    assert chunk > 0
    seeds, stash = {}, {}
    for t, j in enumerate(centres):
        if t % chunk == 0:
            seeds[t] = left
        if (t//chunk+1)*chunk < len(centres):
            left = advance(m, left, j-1, True)
    del left
    if verbose:
        print("centres", centres[[0, -1]], "words", len(words),
              "elapsed", monotonic()-start, flush=True)
    vertices = np.empty((len(centres), len(NAMES), len(a), len(b)))
    means = np.empty(vertices.shape[:2])
    lx = np.empty((len(centres), len(NAMES), len(a)))
    rx = np.empty_like(lx)
    check = max(np.max(abs(a.imag)), np.max(abs(b.imag)))
    ref = None
    rows = dict(mean=means, centre_left=lx, centre_right=rx, vertex=vertices)
    stop = len(centres)
    if resume:
        with np.load(resume, allow_pickle=False) as old:
            if str(old["source"]) != source or not np.array_equal(W, old["W"]):
                raise ValueError("checkpoint source mismatch")
            if not np.array_equal(centres, old["centres"]):
                raise ValueError("checkpoint site mismatch")
            for k, endpoint in (("left", a), ("right", b)):
                np.testing.assert_allclose(old[k], endpoint, atol=1.e-12, rtol=1.e-12)
            stop = int(old["remaining"])
            assert 0 <= stop < len(centres)
            ref = old["corr"]
            assert ref.shape == (len(a), len(b))
            assert 0 <= float(old["check"]) < 1.e-8
            check = max(check, float(old["check"]))
            for k, x in rows.items():
                assert x[stop:].shape == old[k].shape
                x[stop:] = old[k]
        for j in centres[stop:][::-1]:
            right = advance(m, right, j+1, False)
    for t in reversed(range(stop)):
        j = centres[t]
        if not stash:
            k = t//chunk*chunk
            stash[k] = seeds.pop(k)
            for i in range(k+1, t+1):
                stash[i] = advance(m, stash[i-1], centres[i-1]-1, True)
        L = stash.pop(t)+[identity(m, j-1, True)]
        R = right+[identity(m, j+2, False)]
        back = {s: [step_right(m, j+1, (x, 0), op)[0] for x in R]
                for s, op in SINGLE.items()}
        block = np.zeros((len(NAMES), len(L), len(R)), complex)
        for s, op in SINGLE.items():
            first = [Z._transfer(m, j-1, x, 0, op)[0] for x in L]
            for y, middle in SINGLE.items():
                tails = [(u, words[s+y+u]) for u in SINGLE if s+y+u in words]
                if not tails and s+y != "II":
                    continue
                pair = [Z._transfer(m, j, x, int(s in "XY"), middle)[0] for x in first]
                if s+y == "II":
                    base = matrix(pair, back["I"])
                    if ref is None:
                        ref = base[:-1, :-1].real.copy()
                    check = max(check, np.max(abs(base[:-1, :-1]-ref)),
                                np.max(abs(base[-1, :-1])), np.max(abs(base[:-1, -1])),
                                abs(base[-1, -1]-1))
                for u, coeff in tails:
                    block += coeff[:, None, None]*matrix(pair, back[u])
        right = back["I"][:-1]
        check = max(check, np.max(abs(block.imag)))
        means[t] = block[:, -1, -1].real
        lx[t] = block[:, :-1, -1].real
        rx[t] = block[:, -1, :-1].real
        vertices[t] = block[:, :-1, :-1].real-means[t, :, None, None]*ref
        del L, R, first, pair, back
        if save and t % chunk == 0:
            tmp = Path(save).with_suffix(".tmp")
            with tmp.open("wb") as fd:
                np.savez(fd, source=source, W=W, centres=centres, corr=ref, remaining=t,
                         check=check, left=a, right=b, **{k: x[t:] for k, x in rows.items()})
            tmp.replace(save)
        if verbose and t % 8 == 0:
            print("remaining", t, "elapsed", monotonic()-start, "error", check, flush=True)
    assert check < 1.e-8
    result = dict(left=a.real, right=b.real, corr=ref, mean=means,
                  centre_left=lx, centre_right=rx, vertex=vertices)
    assert all(np.all(np.isfinite(x)) for x in result.values())
    return centres, result, float(check)


def write(out, tag, meta, arrays):
    path = Path(out)/tag
    meta["shapes"] = {k: list(v.shape) for k, v in arrays.items()}
    path.with_suffix(".json").write_text(json.dumps(meta, indent=2)+"\n")
    with path.with_suffix(".csv").open("w", newline="") as stream:
        rows = csv.writer(stream, lineterminator="\n")
        for name, array in arrays.items():
            for j, row in enumerate(array.reshape(-1, array.shape[-1])):
                rows.writerow((name, j, *row))


def read(base):
    meta = json.loads(Path(base).with_suffix(".json").read_text())
    parts = {name: [] for name in meta["shapes"]}
    with Path(base).with_suffix(".csv").open() as stream:
        for name, index, *values in csv.reader(stream):
            assert int(index) == len(parts[name])
            parts[name].append(list(map(float, values)))
    arrays = {name: np.asarray(rows).reshape(meta["shapes"][name]) for name, rows in parts.items()}
    assert all(np.all(np.isfinite(a)) for a in arrays.values())
    return meta, arrays


def main(plan, tag, chunk=None, resume=None):
    start = monotonic()
    spec, = [r for r in json.loads(Path(plan).read_text())["runs"] if r["tag"] == tag]
    assert spec["model"] == {"name": "p153c"} and tag == Path(tag).name
    folder = Path.home()/"cd-conjecture/ckpt/d2c2_20261211"/tag
    tensor, record = folder/"mps.npz", folder/"record.json"
    raw = record.read_bytes()
    rec = json.loads(raw)
    assert rec["tag"] == tag and rec["status"] == "done"
    for key in ("L", "P", "seed", "model"):
        assert rec["run"][key] == spec[key]
    stamp = tensor.stat()
    with tensor.open("rb") as fd:
        digest = hashlib.file_digest(fd, "sha256").hexdigest()
    m, extra = Z.MPS.load(tensor)
    assert (m.L, m.P) == (spec["L"], spec["P"])
    if extra:
        payload = json.loads(extra)
        assert payload["rec"]["tag"] == tag and payload["rec"]["status"] == "done"
        assert payload.get("mid") is None
    m.schmidt_form()
    err = float(np.max(abs(np.array(m.entropies())-rec["stages"][-1]["S"])))
    assert err < 1.e-8
    print("Schmidt error", err, "elapsed", monotonic()-start, flush=True)
    xs, width, W = weight(m.L)
    signature = (tag, digest, hashlib.sha256(raw).hexdigest(), NAMES)
    dest = Path("../results")/(tag+"_partial.npz") if chunk else None
    centres, data, check = triple(m, W, chunk=int(chunk) if chunk else None,
                                  save=dest, resume=resume, source=json.dumps(signature))
    assert tensor.stat().st_mtime_ns == stamp.st_mtime_ns and record.read_bytes() == raw
    meta = dict(tag=tag, run=spec, probes=list(NAMES[2:6]), middle=list(NAMES),
                centres=centres.tolist(), anchors=xs.tolist(), width=width,
                entropy_err=err, source_sha256=digest,
                record_sha256=hashlib.sha256(raw).hexdigest(), timing=monotonic()-start,
                internal_err=check)
    write("../results", tag, meta, data)
    print("Completed", tag, "error", check, "elapsed", monotonic()-start, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
