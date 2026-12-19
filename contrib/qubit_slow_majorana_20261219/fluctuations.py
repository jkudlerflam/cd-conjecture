"""Small-ring matrix checks of the centred response and pure fields."""
import numpy as np
from balanced import fields


def check(n, tau, sign):
    u = fields(n)
    ident = np.eye(u.shape[-1])
    z = 4/np.pi**2
    b = np.stack([(1j*(-1)**j*(1 if j+1 < n else -1))*(u[j] @ u[(j+1)%n])
                  for j in range(n)])
    parity = (-1)**np.arange(n)
    h = np.einsum('j,jab->ab', tau-sign*z*parity, b)
    g = np.linalg.eigh(h)[1][:, 0]
    m = np.array([(g.conj() @ v @ g).real for v in b])
    d = np.zeros((n, n), complex)
    for j in range(n):
        r = (j+1) % n
        w = 2j*(tau*parity[j]-sign*z)*(1 if j+1 < n else -1)
        d[j, r], d[r, j] = w, -w
    e, vec = np.linalg.eigh(d)
    p = vec[:, e>0] @ vec[:, e>0].conj().T
    s = (p.T @ u.reshape(n, -1)).reshape(u.shape)
    c = 1j*(s[3] @ s[1] @ s[2]-s[3] @ s[4] @ s[5])
    tests = [u[4], c, c.conj().T]
    k = np.exp(-np.minimum(np.arange(n), n-np.arange(n))/2)
    k *= parity
    k -= np.mean(k)
    k /= sum(abs(k))
    a = b-m[:,None,None]*ident
    q = sum(k[r]*(a @ np.roll(a, r, axis=0)).sum(axis=0) for r in range(n))
    weights = np.stack([np.roll(k, j) for j in range(n)])
    ref = np.einsum('jk,kab->jab', weights, a)
    for test in tests:
        t = b @ test-test @ b
        left = q @ test-test @ q
        right = (t @ ref + ref @ t).sum(axis=0)
        assert np.linalg.norm(left-right) < 1e-11
    # A discrete Fourier convention with unnormalised forward transform.
    kx = np.fft.fft(k)
    assert np.isclose(np.vdot(kx,kx).real/n, np.dot(k,k))
    assert np.max(abs(weights @ m - (m @ parity/n)*kx[n//2]*parity)) < 1e-12
    assert np.linalg.norm(c.conj().T @ g) < 1e-12


if __name__ == '__main__':
    for n in (8, 12):
        for tau in (-.13, 0., .16):
            for sign in (-1, 1):
                check(n, tau, sign)
    print("36 centred commutator tests agree to 1e-11")
    print("12 staggered means and pure annihilators agree to 1e-12")
