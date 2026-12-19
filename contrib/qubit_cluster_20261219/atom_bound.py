"""Infinite three-body residual certificate for the dressed qubit atom."""
import sys
from flint import arb, ctx
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve

ctx.prec = 192


def critical():
    f = lambda r: r**3+r**2+5*r-3
    a, b = arb(0), arb(1)
    for _ in range(160):
        c = (a+b)/2
        if f(c) < 0:
            a = c
        else:
            assert f(c) > 0
            b = c
    r = a.union(b)
    return 2+r+1/r


def coefficient(u, size, z=arb(0)):
    b = arb(4)/3
    mu = 2-2*u+z
    gap = 3*u-13-2*z
    assert gap > 0
    lam = (mu+(mu**2-4).sqrt())/2
    alpha = b/(-2*mu-arb(2)/3+2*lam)

    def pair(a):
        return alpha*lam**((a-3)//2) if a % 2 else arb(0)

    def array(i, j):
        return pair(i)+(-1)**i*pair(j)+pair(i+j)

    def neighbors(i, j):
        pot = {2: -2, 3: -arb(2)/3}
        yield (i, j), -3*mu+z+pot.get(i, 0)+pot.get(j, 0)
        for k in [-2, -1, 1, 2]:
            t = (-u if abs(k) == 1 else arb(1))
            if i-k >= 2:
                yield (i-k, j), t*(-1)**abs(k)
            if i+k >= 2 and j-k >= 2:
                yield (i+k, j-k), t
            if j+k >= 2:
                yield (i, j+k), t

    def source(i, j):
        return b*(int(i == 3)+(-1)**i*int(j == 3))-sum(
            t*array(*v) for v, t in neighbors(i, j))

    seeds = {(i, j): source(i, j) for i in (2, 3) for j in range(2, 6)}
    norm = sum(seeds[i, j]*seeds[i, j] for i in (2, 3) for j in (2, 3))
    ry = sum(array(i, j)*seeds[i, j] for i in (2, 3) for j in (2, 3))
    for i in (2, 3):
        for j in (4, 5):
            norm += 2*seeds[i, j]**2/(1-lam**2)
            ry += 2*seeds[i, j]*(pair(i)/(1-lam)+(array(i, j)-pair(i))/(1-lam**2))

    def Y(i, j):
        if i > 3:
            return arb(0) if j > 3 else (-1)**(i+j+1)*Y(j, i)
        if j <= 5:
            return seeds[i, j]
        return seeds[i, 4+j % 2]*lam**((j-4)//2)

    for i in range(2, 14):
        for j in range(2, 14):
            assert (Y(i, j)-source(i, j)).contains(0)
    states = [(i, j) for i in range(2, size+1) for j in range(2, size+1)]
    ix = {v: k for k, v in enumerate(states)}
    row, col, val = [], [], []
    for v in states:
        for w, e in neighbors(*v):
            if w in ix:
                row.append(ix[v])
                col.append(ix[w])
                val.append(float(e))
    M = sp.csr_matrix((val, (row, col)), shape=(len(states),)*2)
    trial = spsolve(M, list(map(float, (Y(*v) for v in states))))
    # Every float is now just a proposed finite-support vector.
    q = {v: arb(float(x)) for v, x in zip(states, trial)}
    result, residual = arb(0), norm
    for i in range(2, size+3):
        for j in range(2, size+3):
            Aq = sum(t*q.get(w, 0) for w, t in neighbors(i, j))
            y = Y(i, j)
            result += (2*y-Aq)*q.get((i, j), 0)
            residual += Aq*(Aq-2*y)
    assert residual.upper() >= 0
    error = residual.upper()/gap
    answer = 26-16*u+8*z+8*b*alpha-ry-result
    return answer.union(answer-error), error


if __name__ == "__main__":
    size = int(sys.argv[1]) if len(sys.argv) > 1 else 46
    for u in (critical(), arb(9)/2, arb(5), arb(8)):
        sig, error = coefficient(u, size)
        if size == 46:
            assert error < arb("1e-28")
            if u.overlaps(critical()):
                assert arb("-44.06221279964411652") < sig < arb("-44.06221279964411651")
        print("u", u.str(16), "extent", size, "sigma", sig.str(20),
              "residual bound", error.str(4), flush=True)
