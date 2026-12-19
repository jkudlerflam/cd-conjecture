"""Read-only endpoint-current covariances through the middle of a four-term chain."""
from pathlib import Path
import hashlib
import sys
import json
from time import monotonic
import numpy as np
from detuned import Z, weight, endpoints, advance, matrix, identity, write
from vertex import raw


def half(m, W, left, verbose):
    cut, blocks, means = endpoints(m, W if left else W[:, ::-1], left)
    edge = np.flatnonzero(W.any(axis=0))
    js = np.arange(edge[-1]+3, m.L-edge[0])
    if not left:
        js = m.L-1-js
    assert js.min() >= 1 and js.max() < m.L-1
    corr = np.zeros((m.L, len(means), 4))
    check = np.max(abs(means.imag))
    start = monotonic()
    for k, j in enumerate(js):
        target = j-1 if left else j+2
        while cut != target:
            assert cut < target if left else cut > target
            blocks = advance(m, blocks, cut if left else cut-1, left)
            cut += 1 if left else -1
        c = matrix(blocks, raw(m, j, not left)+[identity(m, cut, not left)])
        corr[j] = c[:, :4].real
        check = max(check, np.max(abs(c.imag)), np.max(abs(c[:, 4])))
        if verbose and k % 24 == 0:
            print("left", left, "site", j, "error", check,
                  "elapsed", monotonic()-start, flush=True)
    return corr, means.real, check


def scan(m, W, verbose=True):
    a, l, err1 = half(m, W, True, verbose)
    b, r, err2 = half(m, W, False, verbose)
    def average(X, filt):
        return np.einsum('jai,uj->aui', X, filt).reshape(len(l), len(l))
    c, check = average(a, W[:, ::-1]), average(b, W).T
    err = float(max(err1, err2, np.max(abs(c-check))))
    assert err < 1.e-9
    lo = np.flatnonzero(W.any(axis=0))[-1]+3
    mid = np.arange(lo, m.L-lo)
    return mid, dict(left=l, right=r, corr=c, arm_left=a[mid], arm_right=b[mid]), err


def main(plan, tag):
    start = monotonic()
    spec, = [r for r in json.loads(Path(plan).read_text())['runs'] if r['tag'] == tag]
    assert spec['model'] == dict(name="fourterm", delta=.1875, hfield=1.783)
    assert tag == Path(tag).name
    folder = Path.home()/"cd-conjecture/ckpt/d2c2_20261211"/tag
    tensor, record = folder/"mps.npz", folder/"record.json"
    raw_record = record.read_bytes()
    rec = json.loads(raw_record)
    assert rec["tag"] == tag and rec["status"] == "done"
    for k in ("L", "P", "seed", "model"):
        assert rec["run"][k] == spec[k]
    stamp = tensor.stat()
    with tensor.open("rb") as f:
        digest = hashlib.file_digest(f, "sha256").hexdigest()
    m, _ = Z.MPS.load(tensor)
    assert (m.L, m.P) == (spec["L"], spec["P"])
    m.schmidt_form()
    err = float(np.max(abs(np.array(m.entropies())-rec["stages"][-1]["S"])))
    assert err < 1.e-8
    print("Schmidt error", err, "elapsed", monotonic()-start, flush=True)
    xs, width, W = weight(m.L)
    sites, vals, error = scan(m, W)
    assert tensor.stat().st_mtime_ns == stamp.st_mtime_ns and record.read_bytes() == raw_record
    meta = dict(tag=tag, run=spec, probes=['n','D1','K1','D2'], centres=sites.tolist(),
                anchors=xs.tolist(), width=width, entropy_err=err, source_sha256=digest,
                record_sha256=hashlib.sha256(raw_record).hexdigest(), timing=monotonic()-start,
                internal_err=error)
    write("../results", tag+"_arms", meta, vals)
    print("Completed", tag, "error", error, "elapsed", monotonic()-start, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
