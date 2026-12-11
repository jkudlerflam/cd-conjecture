"""Load member T, M as mpmath matrices (inputs only; uses repo members.py for the certified transfer)."""
import sys, os
sys.dont_write_bytecode = True
R = "/home/user/cd-conjecture/contrib/c_numerics_20261211/effective_d8"
sys.path.insert(0, R)
import mpmath as mp
import members
def get(name):
    if name.startswith("wall"): return members.wall(int(name[4:]))
    return {"coef2": members.coefficient_n2, "chiral11": members.chiral, "dyadic11": members.dyadic_n11}[name]()
def mats(m):
    n = m["n"]
    q = lambda x: mp.mpf(int(x.p))/int(x.q)
    T = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            T[i, j] = q(m["T"][i, j])
    u, chi = q(m["u"]), q(m["chi"])
    M = mp.matrix(n, n)
    for i in range(n):
        M[i, i] = u
        if i+1 < n: M[i, i+1] = 1j*chi; M[i+1, i] = -1j*chi
    return T, M
