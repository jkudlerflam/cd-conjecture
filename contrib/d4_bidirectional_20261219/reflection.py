"""Reflected Pfaffian and two exact spacing and crossing certificates."""
from bridge import C, ctx, arb, transfer


def pf(A):
    # Skew elimination. Operations enclose the true skew matrix.
    M = A.tolist()
    out = arb(1)
    while M:
        j = max(range(1,len(M)),key=lambda i:float(abs(M[0][i])))
        p = M[0][j]
        assert abs(p)>0
        out *= p if j % 2 else -p
        ids = [k for k in range(1,len(M)) if k != j]
        M = [[(M[i][k]-(M[0][i]*M[j][k]-M[0][k]*M[j][i])/p)
              for k in ids] for i in ids]
    return out


def reflected(n, h, m, *, fee=0, tau=None, side=None):
    R = []
    mix = None if tau is None else (tau, tau)
    B, z = transfer(n,h,m,reflection=R,fee=fee,mix=mix)
    if side is not None:
        gap, amp = side
        assert gap > 0
        B += transfer(n,h,m,fee=fee,mix=(amp,amp),pin_gap=gap)[0]
    O = R[0]
    assert all(x.contains(0) for x in (O-O.transpose()).entries())
    assert all(x.contains(0) for x in (O*O-C.eye(n)).entries())
    assert sum(O[i,i] for i in range(n)).contains(0)
    K, L = O*B, O*B.transpose()
    for M in (K,L):
        assert all(x.contains(0) for x in (M+M.transpose()).entries())
    return K,L,z


if __name__=="__main__":
    ctx.prec = 640
    h,m = (50792,-135178,-135182,-166462),-174686
    B, z = transfer(4,h,m)
    tail = C.spacing(4,h,m,225000,13500,z)
    s = C.signs(B,[0,1,4])
    assert s[0]>0 and s[1]<0 and s[2]>0
    print("n=4 tail",tail,"grid 0,1,4",*[x.str(8) for x in s])

    u = 10**12
    h,m = (2*u,2*u,2*u,6*u),-5131544327769
    K,L,z = reflected(6,h,m)
    tail = C.spacing(6,h,m,9*u,u//8,z)
    ratio = pf(K+L)/pf(K)
    assert 5 < ratio < 6
    print("n=6 tail",tail,"ratio",ratio.str(12))
