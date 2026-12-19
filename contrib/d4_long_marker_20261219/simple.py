"""Exact leading minors for the unit-coefficient run Hamiltonians."""
from fractions import Fraction as F


def inertia(k, cut, ends=True):
    """Signs of successive leading principal minors, via fraction-free elimination."""
    n = 1<<k
    p,q = cut.numerator,cut.denominator
    A = [[0]*n for _ in range(n)]
    for i in range(n):
        A[i][i] = -p
        for j in range(k-1):
            pair = (i>>j)&3
            if pair:
                A[i][i] += q
            if pair in (1,2):
                A[i][i^(3<<j)] -= q
        A[i][i^1] += q
        if ends:
            A[i][i^(n>>1)] -= q
    assert all(A[i][j]==A[j][i] for i in range(n) for j in range(i))
    prev = 1
    neg = 0
    for i in range(n):
        pivot = A[i][i]
        assert pivot
        neg += int(prev*pivot<0)
        for a in range(i+1,n):
            for b in range(i+1,n):
                u = pivot*A[a][b]-A[a][i]*A[i][b]
                A[a][b],r = divmod(u,prev)
                assert not r
        prev = pivot
    return neg


def check(k,cut,count,ends=True):
    assert inertia(k,cut,ends)==count
    print("run" if ends else "left end",k,"below",cut,":",count)


if __name__=="__main__":
    for k,a in enumerate((1001,1293,1434,1511,1557),2):
        check(k,F(-a,1000),0)
    check(4,F(-1433,1000),1)
    check(4,F(-1),1)
    check(3,F(-86,100),0,False)
