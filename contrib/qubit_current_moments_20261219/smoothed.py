"""Accumulate filtered left insertions on the fly, starting at their common cut."""
import hashlib
import json
from pathlib import Path
import sys
from time import monotonic

import numpy as np
from scan import Z, insert, NAMES
from speeds import window


def filters(L):
    grid = [(x, w) for x in (L//4, 3*L//8)
            for w in ([4, 5, 7] if L == 128 else [5, 7, 11])]
    W = np.zeros((len(grid), L))
    for row, (x, w) in zip(W, grid):
        i, z = window(x, w)
        assert min(i) >= 2 and max(i) < L-7
        row[i] = z
    return np.array(grid), W


def smoothed(m, W, verbose=True):
    start = monotonic()
    n = len(NAMES)
    end = np.array([np.flatnonzero(w)[-1] for w in W])
    first = min(np.where(W)[1])
    assert first >= 2 and max(end) < m.L-7
    means = np.zeros((m.L, n), complex)
    left = np.zeros((len(W), n), complex)
    corr = np.zeros((len(W), m.L, n, n), complex)
    active = {}
    error = 0.
    # At the start of the pass for j, all active insertions have reached
    # cut j-2. Add the next left site j-4 at cut j-1 AFTER the pass.
    for j in range(first+4, m.L-2):
        if j >= min(end)+5:
            right = insert(m, j, False)
            for b, blocks in enumerate(right):
                means[j, b] = sum(np.dot(m.lam[j-2][p]**2, np.diag(y))
                                  for p, y in blocks.items())
            for k, rows in active.items():
                if j < end[k]+5:
                    continue
                for a, x in enumerate(rows):
                    error = max(error, abs(Z._close(x, 0)-left[k, a]))
                    for b, y in enumerate(right):
                        corr[k, j, a, b] = sum(np.einsum('ij,ji->', u, y[p])
                                                for p, u in x.items() if p in y)
                corr[k, j] -= np.outer(left[k], means[j])
            del right
        if j < m.L-3:
            for k in active:
                active[k] = [Z._transfer(m, j-2, x, 0)[0] for x in active[k]]
        i = j-4
        ks = np.flatnonzero(W[:, i])
        if len(ks):
            added = insert(m, i, True)
            for k in ks:
                if k not in active:
                    active[k] = [{} for _ in added]
                for a, (dest, src) in enumerate(zip(active[k], added)):
                    left[k, a] += W[k, i]*Z._close(src, 0)
                    for p, u in src.items():
                        if p in dest:
                            dest[p] += W[k, i]*u
                        else:
                            dest[p] = W[k, i]*u
            del added
        if verbose and j % 8 == 0:
            print(f"centre {j} / {m.L-3}, elapsed {monotonic()-start:.1f}s", flush=True)
    error = float(max(error, *(np.max(np.abs(x.imag)) for x in (means, left, corr))))
    assert error < 1e-8, error
    return means.real, left.real, corr.real, error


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
    grid, W = filters(m.L)
    means, left, corr, error = smoothed(m, W)
    meta = dict(tag=tag, run=spec, probes=NAMES, source_sha256=digest, entropy_err=err,
                record_sha256=hashlib.sha256(raw).hexdigest(), timing=monotonic()-start,
                internal_err=error)
    assert np.isfinite(corr).all() and np.isfinite(means).all()
    np.savez_compressed(Path("../results")/(tag+"_smooth.npz"), means=means, corr=corr,
                        left=left, grid=grid, W=W, extra=json.dumps(meta))
    print("Completed", tag, "error", error, "elapsed", monotonic()-start, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
