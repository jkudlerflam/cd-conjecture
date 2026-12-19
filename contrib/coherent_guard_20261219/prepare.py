"""Compare a reflection-symmetric open four-site bond sum with its boundary state."""
from functools import reduce
import numpy as np

I = np.eye(2)
P = {"I": I, "X": np.array([[0., 1.], [1., 0.]]), "Z": np.diag([1., -1.]),
     "0": np.diag([1., 0.]), "1": np.diag([0., 1.])}


def op(w):
    return reduce(np.kron, [P[z] for z in w])


def reflect(w):
    return op(w)+op(w[::-1])


D = reflect("10II") + op("I01I")+op("I10I")
U = -.5*reflect("IXII")+1.5*reflect("ZXII")
V = reflect("XXII")
B = 2*op("IXXI")+reflect("1III")
state = np.zeros(16)
state[0], state[7], state[14] = np.sqrt(.5), .5, .5


def check():
    ids = [0, 6, 7, 14, 15]
    p = I16[:, ids]
    inv = np.diag([0 if a == 0 else 1/a for a in np.diag(D)])
    assert np.array_equal(D@p, np.zeros_like(p))
    assert np.array_equal(p.T@(B-U@inv@U)@p, -2*np.eye(5))
    star = -p.T@(U@inv@V+V@inv@U)@p
    expect = np.zeros((5, 5))
    expect[0, 2:4] = expect[2:4, 0] = -2
    assert np.array_equal(star, expect)
    print("t     scaled shift    scaled gap      state error      joint parity")
    for j in (2, 3, 4, 5, 6, 7, 8, 9, 12, 16):
        t = 2.**(-j)
        h = D/t**4+U/t**2+V/t+B
        # Eliminate the large diagonal to avoid subtracting errors of size t^-4.
        q = I16[:, [i for i in range(16) if i not in ids]]
        d, v, b = q.T@h@q, q.T@h@p, p.T@h@p
        w, a = [], np.zeros((16, 1))
        for k in (0, 1):
            value = -2.
            for _ in range(32):
                aux = np.linalg.solve(d-value*np.eye(11), v)
                vals, vecs = np.linalg.eigh(b-v.T@aux)
                value = vals[k]
            w.append(value)
            if k == 0:
                g = (p - q@aux)@vecs[:, 0]
                a[:, 0] = g/np.linalg.norm(g)

        err = np.linalg.norm(a[:, 0]-np.sign(a[0, 0])*state)
        z = a[:, 0] @ op("ZZZZ") @ a[:, 0]
        print(f"{t:.6f} {(w[0]+2)/t:12.7f} {(w[1]-w[0])/t:13.7f} {err:14.7g} {z:18.7g}")


I16 = np.eye(16)
if __name__ == "__main__":
    check()
