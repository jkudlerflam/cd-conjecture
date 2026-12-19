"""Check the normalized low square and the block compression for finite matrices."""
import numpy as np
from balanced import fields


def scalar(rng):
    count = 0
    for n in (4, 8, 12):
        ops = fields(n)
        for _ in range(5):
            t = rng.normal(size=(n, n))
            x = 1j*(t-t.T)/np.sqrt(n)
            h = rng.normal(size=(n, n))
            ki = np.linalg.inv(np.eye(n) + h @ h.T/n)
            a = np.eye(n)+ki @ x
            c = ki @ x-x @ ki
            assert np.linalg.norm(a @ a.T-np.eye(n)+ki @ x @ x @ ki-c)<1e-12
            v = (a @ ops.reshape(n, -1)).reshape(ops.shape)
            square = (v.conj().transpose(0,2,1) @ v).sum(axis=0)
            test = sum(d @ e for d,e in zip(v, (c.conj().T @ v.reshape(n,-1)).reshape(ops.shape)))
            want = np.linalg.norm(c)**2
            assert np.linalg.norm((test+test.conj().T)/2-want*np.eye(len(test)))<1e-11
            assert want <= 2*np.linalg.norm(a,2)**2*np.linalg.eigvalsh(square)[0]+1.e-11
            count += 1
    print(count, "scalar inequalities and Hermitian-part identities through 12 Majoranas")


def blocked(rng):
    # Slow coefficients are noncommuting Hermitian matrices on an auxiliary space.
    n = 256
    weights = []
    for r in range(n):
        t = rng.normal(size=(3, 3))+1j*rng.normal(size=(3, 3))
        t += t.conj().T
        weights.append(t/np.linalg.norm(t,2))
    weights = np.array(weights)
    k = np.arange(n)*2*np.pi/n + np.pi/n
    q0 = k[abs(np.angle(np.exp(1j*k)))<.06]
    q = np.r_[q0, q0+np.pi]
    j = np.arange(n)
    rho = (-1)**j
    u = np.exp(1j*np.outer(j,q))/np.sqrt(n)
    s = np.exp(1j*q)

    def compress(b):
        t = np.einsum("jr,jab,js->rasb",u.conj(),b,u)
        return (-1j*t*(s[None,None,:,None]-s.conj()[:,None,None,None])).reshape(3*len(q),-1)

    for length in (4,8,16):
        arr = (rho[:,None,None]*weights).reshape(n//length,length,3,3)
        d = arr[:,:-1].sum(axis=1)/length
        alt = rho[:,None,None]*np.repeat(d,length,axis=0)
        test = compress(weights)-compress(alt)
        assert np.linalg.norm(test-test.conj().T)<1.e-12
        assert np.linalg.norm(test,2) <= 8*(length*.06+1/length)
        v = (rho[:,None,None]*(weights-alt)).reshape(n//length,length,3,3)
        assert np.max(abs(v.sum(axis=1)-arr[:,-1]))<1.e-12
    print("3 staggered block projections with the antiperiodic seam checked")


if __name__ == "__main__":
    generator = np.random.default_rng(620)
    scalar(generator)
    blocked(generator)
