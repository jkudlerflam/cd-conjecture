"""Enclose all near-optimal transport matrices using a four-row Gram factor."""
from flint import arb, ctx
from transport import THRESHOLDS, bound, rows, load, mat
from wave_bounds import positive
from common_wave import eigen_lower
import numpy as np


def components(key):
    data = [rows(k) for k in key.split("+")]
    sol = load(key)
    r, q = (2.554288726872896, .47881) if key == "even128" else (4, .6)
    T = mat(sol.get("lower", sol["T"]))
    w = sol.get("lower_weights", sol["weights"])
    base, gram, _ = bound(data, T, w, r, q)
    u, V = np.linalg.eigh(np.array(gram.tolist(), dtype=float))
    M = mat(np.sqrt(u[4:]-u[3])[:,None]*V.T[4:])
    g = gram-M.transpose()*M
    lower = base+sum(list(eigen_lower(g))[:4])
    return lower, arb(r), mat([v[:4] for v in M.tolist()]), mat([v[4:] for v in M.tolist()])


BUDGETS = {"even128": [1046636, 1046735],
           "even256": [911158, 911257, 1000000],
           "odd256": [911261, 911360, 1000000],
           "even256+odd256": [1238176, 1238275, 1250000]}


def trial(key, digits=5):
    lower, r, C, D = components(key)
    I = mat(np.eye(4))
    for q in BUDGETS[key]:
        eps = arb(q)/10**8
        delta = eps**2-lower
        assert delta > 0 and positive(C.transpose()*C-I*delta)
        def sign(k):
            x = r*k/(10**digits)
            M = D-C*x
            if positive(M.transpose()*M-I*((1+x*x)*delta)):
                return 1 if M.det() > 0 else -1 if M.det() < 0 else 0
            return 0
        def test(k, s):
            return sign(k)==s and sign(-k)==s
        center = np.linalg.eigvals(np.linalg.solve(np.array(C.tolist(),float), np.array(D.tolist(),float)))/float(r)
        s = sign(0)
        assert s != 0
        a,b = [round(v.real*10**digits) for v in sorted(center)[2:]]
        n=10**digits
        good=[k for k in range(a,b,max(1,(b-a)//100)) if test(k,-s)]
        assert good and test(n,s)
        def edge(a,b,s):
            assert test(a,s)
            while abs(a-b)>1:
                c = (a+b)//2
                if test(c,s):
                    a = c
                else:
                    b = c
            return a
        ends = (edge(0,a,s), edge(good[0],a,-s), edge(good[-1],b,-s), edge(n,b,s))
        assert 0 < ends[0] < ends[1] < ends[2] < ends[3]
        assert all(test(k,t) for k,t in zip(ends, [s,-s,-s,s]))
        print("budget /1e8", q, "endpoints /1e5", *ends)


if __name__ == "__main__":
    ctx.prec = 192
    for key in THRESHOLDS:
        print(key,flush=True)
        trial(key)
