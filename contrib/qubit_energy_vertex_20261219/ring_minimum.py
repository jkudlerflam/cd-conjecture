"""Check the finite three-moment count of the 24-site negative sign block."""
from strip_ring import Path, direct, read, SETS, rings, eigvalsh
from completion import factors, realization, check

if __name__ == "__main__":
    C=next(Q[2:,2:] for L,m,Q in rings() if L==24 and m==2)
    for f in ("flux_even256.csv","flux_odd256.csv"):
        A,U=list(direct(read(Path(f)),SETS["all"]))[1]
        D,R,S,K=factors(A,U,C)
        assert min(eigvalsh(K))>.8 and min(eigvalsh(R-D@D))>5
        print(f,"K",eigvalsh(K),"M",eigvalsh(R-D@D))
        F,v=realization(A,U,C)
        check(A,U,C,4)
        print("one realization",v)
