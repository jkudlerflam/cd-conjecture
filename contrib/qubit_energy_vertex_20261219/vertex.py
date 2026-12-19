"""Filtered outer probes and an interior physical energy on a saved qubit state."""
import hashlib
import json
from pathlib import Path
import sys
from time import monotonic

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "qubit_current_moments_20261219"))
from scan import MAT, Z, step_right
from ops import O, NAMES
from speeds import window


def add(x, y, scale):
    for k, a in y.items():
        if k in x:
            x[k] += scale*a
        else:
            x[k] = scale*a


def weight(L):
    xs = np.arange(2, 5)*(L//16)
    w = {128: 5, 256: 9}[L]
    rows = np.zeros((len(xs), L))
    for a, x in enumerate(xs):
        i, z = window(x, w)
        rows[a, i] = z
    return xs, w, rows


def raw(m, j, left):
    # Build the four insertions at site j between cuts j-1 and j+2.
    cache = {"": Z._start_env(m, j-1) if left else None}

    def get(w):
        if w not in cache:
            if left:
                cache[w] = Z._transfer(m, j-2+len(w), *get(w[:-1]), MAT[w[-1]])
            else:
                cache[w] = step_right(m, j+2-len(w), get(w[:-1]), MAT[w[-1]])
        return cache[w]
    ans = []
    for op in O:
        row = {}
        for s, c in op.items():
            assert s[0] == s[-1] == 'I'
            y, q = get(s[1:-1] if left else s[-2:0:-1])
            assert q == 0
            add(row, y, c)
        ans.append(row)
    return ans


def advance(m, x, i, left, ch="I"):
    if left:
        return [Z._transfer(m, i, a, 0, MAT[ch])[0] for a in x]
    return [step_right(m, i, (a, 0), MAT[ch])[0] for a in x]


def identity(m, cut, left):
    if left:
        return Z._start_env(m, cut)[0]
    return {p: np.eye(d, dtype=complex) for p, d in enumerate(m.D[cut]) if d}


def pair(a, b):
    return sum(np.einsum("ij,ji->", x, b[p]) for p, x in a.items() if p in b)


def matrix(a, b):
    return np.array([[pair(x, y) for y in b] for x in a])


def endpoints(m, W, left):
    ix = np.where(np.any(W, axis=0))[0]
    assert ix[0] >= 1 and ix[-1] < m.L-1
    indices = (range(ix[0], ix[-1]+1) if left else range(ix[-1], ix[0]-1, -1))
    z = [{} for _ in range(4*len(W))]
    for i in indices:
        if i != indices[0]:
            z = advance(m, z, i+1 if left else i-1, left)
        if np.any(W[:, i]):
            blocks = raw(m, i, left)
            for k in np.flatnonzero(W[:, i]):
                for b, x in enumerate(blocks):
                    add(z[4*k+b], x, W[k, i])
    cut = ix[-1]+2 if left else ix[0]-1
    base, other = identity(m, cut, left), identity(m, cut, not left)
    means = np.array([pair(x, other) for x in z])
    for x, a in zip(z, means):
        add(x, base, -a)
    return cut, z, means


def vertex(m, W, verbose=True):
    # Filter the right side by reflecting each left row about the chain centre.
    start = monotonic()
    lo, left, a = endpoints(m, W, True)
    hi, right, b = endpoints(m, W[:, ::-1], False)
    assert hi >= lo+2
    bonds = np.arange(lo, hi-1)
    stash = {}
    for i in bonds:
        stash[i] = left
        left = advance(m, left, i, True)
    if verbose:
        print("endpoints", len(W), "bonds", lo, hi-2, "elapsed", monotonic()-start, flush=True)
    vertex = np.empty((len(bonds), len(a), len(b)), complex)
    h = np.empty(len(bonds), complex)
    ref, check = None, 0.
    for i in bonds[::-1]:
        left = stash.pop(i)
        extended_l = left+[identity(m, i, True)]
        extended_r = right+[identity(m, i+2, False)]
        l0 = advance(m, extended_l, i, True)
        r0 = advance(m, extended_r, i+1, False)
        base = matrix(l0, r0)
        if ref is None:
            ref = base.copy()
        check = max(check, np.max(abs(ref-base)), np.max(abs(base[-1, :-1])),
                    np.max(abs(base[:-1, -1])), abs(base[-1, -1]-1))
        z = np.zeros_like(base)
        for x, y, c in [('X', 'Y', 19/32), ('Y', 'X', 13/32), ('Z', 'Z', 1.)]:
            # For odd Pauli factors both halves have flipped virtual parity.
            lx = advance(m, extended_l, i, True, x)
            ry = advance(m, extended_r, i+1, False, y)
            z += c*matrix(lx, ry)
            if x == 'Z':
                z -= (1.783/2)*(matrix(lx, r0)+matrix(l0, ry))
        right = r0[:-1]
        h[i-lo] = z[-1, -1]
        vertex[i-lo] = z[:-1, :-1]-h[i-lo]*base[:-1, :-1]
        if verbose and (i-lo) % 8 == 0:
            print("remaining", i-lo, "elapsed", monotonic()-start, flush=True)
    out = [a, b, ref[:-1, :-1], h, vertex]
    check = float(max(check, *(np.max(abs(y.imag)) for y in out)))
    assert check < 1e-8 and all(np.isfinite(y).all() for y in out)
    return bonds, [y.real for y in out], check


def main(plan, tag, *, measure=vertex, suffix='vertex'):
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
    bonds, (a, b, c, h, v), check = measure(m, W)
    meta = dict(tag=tag, run=spec, probes=NAMES[:4], source_sha256=digest, entropy_err=err,
                record_sha256=hashlib.sha256(raw).hexdigest(), timing=monotonic()-start,
                internal_err=check)
    np.savez_compressed(Path("../results")/(tag+"_"+suffix+".npz"),
                        xs=xs, width=width, W=W, bonds=bonds, a=a, b=b, c=c, h=h, v=v,
                        extra=json.dumps(meta))
    print("Completed", tag, "error", check, "elapsed", monotonic()-start, flush=True)


if __name__ == '__main__':
    main(*sys.argv[1:])
