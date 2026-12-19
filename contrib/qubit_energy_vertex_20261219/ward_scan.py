"""Independent endpoint derivatives by leaving each filtered position free in turn."""
import hashlib
import json
from pathlib import Path
import sys
from time import monotonic

import numpy as np
from vertex import Z, NAMES, weight, endpoints, raw, advance, matrix, identity


def partial(m, W, symleft, radius=3, verbose=True):
    start = monotonic()
    cut, filtered, means = endpoints(m, W if symleft else W[:, ::-1], symleft)
    samples = W[:, ::-1] if symleft else W
    valid = np.flatnonzero(np.any(samples, axis=0))
    js = np.arange(valid[0]-radius, valid[-1]+radius+1)
    assert js[0] >= 1 and js[-1] <= m.L-2
    order = js if symleft else js[::-1]
    results = np.zeros((m.L, len(means), 4), complex)
    error = 0.
    for j in order:
        target = j-1 if symleft else j+2
        while cut != target:
            i = cut if symleft else cut-1
            assert 0 <= i < m.L
            filtered = advance(m, filtered, i, symleft)
            cut += 1 if symleft else -1
        outside = identity(m, cut, not symleft)
        error = max(error, np.max(abs(matrix(filtered, [outside]))))
        terms = raw(m, j, not symleft)
        # The filtered rows have zero mean. Array is oriented filtered-first on both passes.
        results[j] = matrix(filtered, terms)
        if verbose and j % 16 == 0:
            print("filtered left", symleft, "site", j, "elapsed", monotonic()-start, flush=True)
    error = float(max(error, np.max(abs(means.imag)), np.max(abs(results.imag))))
    assert error < 1e-8
    return results.real, means.real, error


def scan(m, W, radius=3, verbose=True):
    right, a, ea = partial(m, W, True, radius, verbose)
    left, b, eb = partial(m, W, False, radius, verbose)
    matrix_r = np.einsum("ij,jab->aib", W[:, ::-1], right).reshape(len(a), len(b))
    matrix_l = np.einsum("ij,jab->aib", W, left).reshape(len(b), len(a)).T
    check = float(max(ea, eb, np.max(abs(matrix_l-matrix_r))))
    assert check < 1e-8
    return a, b, left, right, check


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
    xs, width, W = weight(m.L)
    a, b, left, right, check = scan(m, W)
    meta = dict(tag=tag, run=spec, probes=NAMES[:4], source_sha256=digest, entropy_err=err,
                record_sha256=hashlib.sha256(raw).hexdigest(), timing=monotonic()-start,
                internal_err=check)
    np.savez_compressed(Path("../results")/(tag+"_ward.npz"),
                        xs=xs, width=width, W=W, a=a, b=b, left=left, right=right,
                        extra=json.dumps(meta))
    print("Completed", tag, "error", check, "elapsed", monotonic()-start, flush=True)


if __name__ == '__main__':
    main(*sys.argv[1:])
