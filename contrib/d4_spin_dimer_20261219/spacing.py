"""Full local slots and the activated walk in the four-state spacing model."""
from itertools import combinations
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from tiles import words,pair,put,singles,bad
from words import allowed


def marks(w):
    return [i for i in range(len(w)) if pair(w,i)=="AB"]


def gaps(w):
    m=marks(w)
    return [(i,(j-i-1)%len(w)-1) for i,j in zip(m,m[1:]+m[:1])]


def clean(w):
    t=w+w[:5]
    return all(p not in t for p in ["AB0AB","AB00","00AB"])


def dictionary(L):
    legal=list(words(L))
    low=[w for w in legal if allowed(w)]
    base=[w for w in low if singles(w)==0]
    return legal,low,base


def matrices(L,legal,low,base):
    # Columns of C(Y), indexed by word. Rows are charged pairs of slots.
    slots={}
    def build(col,src):
        I,J,V=[],[],[]
        for j,w in enumerate(col):
            for k in range(L):
                for value,p in src.get(pair(w,k),()):
                    y=put(w,k,p)
                    ix=sorted(l for l in {(k-1)%L,k,(k+1)%L} if pair(y,l) in bad)
                    for a,b in combinations(ix,2):
                        if k not in (a,b):
                            continue
                        i=slots.setdefault((y,a,b),len(slots))
                        I.append(i)
                        J.append(j)
                        V.append(value*(1 if k==a else -1)/np.sqrt(len(ix)))
        return (V,(I,J)),len(col)
    raw=[build(legal,{"B1":[(1,"AA"),(1,"BA")],"1A":[(1,"BB")]}),
         build(low,{"A0":[(np.sqrt(2.),"BB")]}),
         build(base,{"00":[(1,"BA")],"B0":[(1,"BB")]}),
         build(base,{"10":[(np.sqrt(2.),"BB")]})]
    return [coo_matrix(m,shape=(len(slots),n)).tocsc() for m,n in raw]


def small(M):
    return np.max(abs(M.data),initial=0.)<1.e-10


def check_price(S,D,base):
    keep=np.flatnonzero(np.diff(S.indptr))
    wrong=np.array([not clean(w) for w in base])
    assert np.array_equal(wrong,np.diff(D.indptr)>0)
    # S has independent nonzero columns by the first-return gap.
    # Work only in connected row components reached by D.
    A=S[:,keep]
    rows=np.unique(D.indices)
    while len(rows):
        cols=np.unique(A[rows,:].tocoo().col)
        larger=np.union1d(rows,A[:,cols].indices)
        if len(larger)==len(rows):
            break
        rows=larger
    if not len(rows):
        return
    T=A[rows,:][:,cols]
    Q=D[rows,:][:,wrong]
    H=(Q.T@Q).toarray()
    if T.shape[1]:
        B=(T.T@Q).toarray()
        H-=B.T@splu((T.T@T).tocsc()).solve(B)
    assert np.linalg.eigvalsh(H).min()>1.e-5


def run(L):
    legal,low,base=dictionary(L)
    S,B,D,E=matrices(L,legal,low,base)
    check_price(S,D,base)
    iy={w:i for i,w in enumerate(low)}
    single=[w for w in low if singles(w)==1]
    ix=[iy[w] for w in single]
    b=B[:,ix]
    assert small(S.T@b) and small(S.T@E)
    assert small(D.T@E) and small(D.T@b)
    gain=B.T@E
    oneterm=B.T@b
    assert small(B[:,[iy[w] for w in base]])
    assert small(gain[[i for i,w in enumerate(low) if singles(w)!=1],:])
    assert small(oneterm[[i for i,w in enumerate(low) if singles(w)!=1],:])
    G=oneterm[ix,:].tolil()
    ids={w:i for i,w in enumerate(single)}
    hop={"A0":"0B","0B":"A0","A1":"1B","1B":"A1"}
    m=2.125
    for i,w in enumerate(single):
        G[i,i]+=m
        for j in range(L):
            p=pair(w,j)
            ys=[]
            if p in hop:
                ys.append(put(w,j,hop[p]))
            if w[j] in "AB":
                ys.append(w[:j]+("A" if w[j]=="B" else "B")+w[j+1:])
            for y in ys:
                if y in iy:
                    assert y in ids
                    G[i,ids[y]]-=1
    assert small((G-G.T).tocoo())
    data=np.array([clean(w) for w in base])
    y=gain[ix,:][:,data].tocsc()
    direct=(E[:,data].T@E[:,data]).tocsc()
    solver=splu(G.tocsc())
    def expected(w):
        total=0.
        for i,k in gaps(w):
            assert k>=3
            f=0.
            for _ in range(2*(k-2)):
                f=1/(m-f)
            total+=1-f/(1+f)
        return total
    diag=[expected(w) for w in base if clean(w)]
    for a in range(0,len(diag),32):
        b=min(a+32,len(diag))
        eff=direct[:,a:b].toarray()-y.T@solver.solve(y[:,a:b].toarray())
        eff[np.arange(a,b),np.arange(b-a)]-=diag[a:b]
        assert np.max(abs(eff))<1.e-10
    print(L,len(legal),len(low),len(base),len(single),len(diag),"error < 1e-10",flush=True)


if __name__=="__main__":
    print("L regular guarded zero_singles one_single templates")
    for L in range(7,11):
        run(L)
