"""Read-only transfer scan for centred physical moments on a four-term MPS."""
from collections import Counter
import hashlib
import json
from pathlib import Path
import sys
from time import monotonic

import numpy as np
from ops import OPS, NAMES

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "qubit_pair_matrix_20261219"))
from measure import Z, step_right  # noqa: E402

MAT = dict(Z.PAULI, I=Z.I2)


def insert(m, j, left):
    """Ten insertions with common cuts at j-2 and j+3."""
    # Count uses of each prefix (read in transfer direction).
    def route(w):
        return w if left else w[::-1]

    uses = Counter()
    for op in OPS:
        for w in op:
            s = route(w)
            while s:
                uses[s] += 1
                if uses[s] > 1:
                    break
                s = s[:-1]
    memo = {'': Z._start_env(m, j-2) if left else None}

    def visit(s):
        if s in memo:
            block = memo[s]
        elif not left and s.strip('I') == '':
            return None
        elif left and s.strip('I') == '':
            block = Z._start_env(m, j-2+len(s))
        else:
            prev = visit(s[:-1])
            op = MAT[s[-1]]
            if left:
                block = Z._transfer(m, j-3+len(s), *prev, op)
            else:
                block = step_right(m, j+3-len(s), prev, op)
        uses[s] -= 1
        if uses[s] > 0:
            memo[s] = block
        elif s:
            memo.pop(s, None)
        return block

    out = []
    for op in OPS:
        x = {}
        for w, c in op.items():
            y, q = visit(route(w))
            assert q == 0
            for p, y0 in y.items():
                if p in x:
                    x[p] += c*y0
                else:
                    x[p] = c*y0
        out.append(x)
    return out


def scan(m, anchors, verbose=True):
    start = monotonic()
    n = len(OPS)
    means = np.zeros((m.L, n), complex)
    corr = np.zeros((len(anchors), m.L, n, n), complex)
    active = {}
    discrepancy = 0.
    for j in range(min(anchors), m.L-2):
        right = insert(m, j, False)
        for b, blocks in enumerate(right):
            means[j, b] = sum(np.dot(m.lam[j-2][p]**2, np.diag(y))
                              for p, y in blocks.items())
        if j in anchors:
            left = insert(m, j, True)
            discrepancy = max(discrepancy, max(abs(Z._close(x, 0)-means[j, a])
                               for a, x in enumerate(left)))
            active[anchors.index(j)] = left
            del left
        for k, rows in list(active.items()):
            i = anchors[k]
            if j-i < 5:
                continue
            for a, x in enumerate(rows):
                for b, y in enumerate(right):
                    corr[k, j, a, b] = sum(np.einsum('ij,ji->', u, y[p])
                                            for p, u in x.items() if p in y)
            corr[k, j] -= np.outer(means[i], means[j])
            if j < m.L-3:
                active[k] = [Z._transfer(m, j-2, x, 0)[0] for x in rows]
        del right
        if verbose and j % 8 == 0:
            print(f"centre {j} / {m.L-3}, elapsed {monotonic()-start:.1f}s", flush=True)
    error = float(max(discrepancy, np.max(abs(corr.imag)), np.max(abs(means.imag))))
    assert error < 1e-8, error
    return means.real, corr.real, error


def main(plan, tag):
    start = monotonic()
    spec, = [r for r in json.loads(Path(plan).read_text())["runs"] if r["tag"] == tag]
    assert spec["model"] == dict(name="fourterm", delta=0.1875, hfield=1.783)
    assert Path(tag).name == tag
    folder = Path.home() / "cd-conjecture/ckpt/d2c2_20261211" / tag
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
    assert tensor.stat().st_mtime_ns == stamp.st_mtime_ns and record.read_bytes() == raw
    m.schmidt_form()
    err = float(np.max(abs(np.array(m.entropies())-rec["stages"][-1]["S"])))
    assert err < 1e-8
    print("Schmidt check", err, "elapsed", monotonic()-start, flush=True)
    anchors = [j+k for j in (m.L//4, 3*m.L//8) for k in range(4)]
    means, corr, error = scan(m, anchors)
    meta = dict(tag=tag, run=spec, probes=NAMES, source_sha256=digest, entropy_err=err,
                record_sha256=hashlib.sha256(raw).hexdigest(), timing=monotonic()-start,
                internal_err=error)
    assert np.isfinite(corr).all() and np.isfinite(means).all()
    np.savez_compressed(Path("../results")/(tag+".npz"), means=means, corr=corr,
                        anchors=anchors, extra=json.dumps(meta))
    print("Completed", tag, "error", error, "elapsed", monotonic()-start, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
