"""Independent Pauli actions on random spin wavefunctions in both parities."""
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
import numpy as np
from detuned import Z, triple, write, read
from verify import dense, pauli


def local(s, j):
    op = lambda site, w: pauli(s, site, w)
    def avg(w):
        return (op(j-1, w)+op(j, w))/2
    return np.array([-.5*op(j, 'Z'), (avg('XY')-avg('YX'))/2,
                     (avg('XX')+avg('YY'))/2, (op(j-1, 'XIY')-op(j-1, 'YIX'))/2])


def bond(s, j):
    c, d = np.cos(1.53)/80, np.sin(1.53)/80
    a = lambda w: pauli(s, j, w)
    return ((1+c)*a("XX")+(c-1)*a("YY")+d*(a("XY")-a("YX")))/2+10*a("ZZ")-(
        19.97589125/2)*(a("ZI")+a("IZ"))+(19.97589125-10)*s


def middle(s, j):
    l, r = bond(s, j-1), bond(s, j)
    a = lambda word: pauli(s, j-1, word)
    x = local(s, j)
    x[0] += s/2
    return np.array([(l+r)/2, 1j*(bond(r, j-1)-bond(l, j)), *x,
                     (a('XIX')-a('YIY'))/2, (a('XIY')+a('YIX'))/2, r-l])


def test(p):
    L = 14
    m = Z.MPS.random(L, p, 20, np.random.default_rng(18108989+p))
    m.schmidt_form()
    psi = dense(m)
    W = np.zeros((2, L))
    W[:, 1:3] = [[.23, .77], [-.4, .91]]
    points, vals, err = triple(m, W, False)

    def outer(filters):
        v = np.concatenate([sum(row[i]*local(psi, i) for i in np.flatnonzero(row))
                            for row in filters])
        means = v@psi.conj()
        return means, v-means[:, None]*psi

    a, left = outer(W)
    b, right = outer(W[:, ::-1])
    corr = left.conj() @ right.T
    reference = dict(left=a, right=b, corr=corr, mean=[], centre_left=[], centre_right=[], vertex=[])
    for j in points:
        v = middle(psi, j)
        h = v @ psi.conj()
        reference["mean"].append(h)
        reference["centre_left"].append(v @ left.conj().T)
        reference["centre_right"].append(v @ right.conj().T)
        acts = np.stack([middle(x, j) for x in right])
        data = np.einsum("ia,jka->kij", left.conj(), acts, optimize=True)
        reference["vertex"].append(data-h[:, None, None]*corr)
    with TemporaryDirectory() as folder:
        partial = Path(folder)/"partial.npz"
        replace = Path.replace

        def interrupt(path, target):
            replace(path, target)
            raise InterruptedError

        with patch.object(Path, "replace", interrupt), np.testing.assert_raises(InterruptedError):
            triple(m, W, False, chunk=3, save=partial, source="sample")
        with np.load(partial) as saved:
            assert 0 < int(saved["remaining"]) < len(points)
        with np.testing.assert_raises(ValueError):
            triple(m, W, False, chunk=2, resume=partial, source="wrong")
        for resume in (partial, None):
            pts, rebuilt, error = triple(m, W, False, chunk=2, resume=resume, source="sample")
            np.testing.assert_array_equal(pts, points)
            for key, arr in vals.items():
                np.testing.assert_allclose(rebuilt[key], arr, atol=1.e-13, rtol=1.e-13)
            err = max(err, error)
        write(folder, "sample", {}, vals)
        _, reread = read(Path(folder)/"sample")
        for key, arr in vals.items():
            np.testing.assert_array_equal(reread[key], arr)
            err = max(err, np.max(abs(arr-np.array(reference[key]))))
    print("L", L, "P", p, "centres", points, "entries", sum(x.size for x in vals.values()),
          "max absolute error", f"{err:.4g}")
    assert err < 1.e-11


if __name__ == "__main__":
    for parity in (0, 1):
        test(parity)
