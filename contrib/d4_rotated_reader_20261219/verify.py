"""Compare whole compressed spectra and local tests on short rings."""
from itertools import product
import numpy as np
from scipy.linalg import null_space,eigvalsh
from reader import R,u,v,cwords,dwords,cd,dc


def put(w,i,s):
    y=list(w)
    for offset,x in enumerate(s):
        y[(i+offset)%len(w)]=x
    return "".join(y)


def regular(w):
    return all(p not in w+w[0] for p in ("ff","ee","fe"))


def templates(w):
    return (w.count("e")==w.count("f")==((w+w[0]).count("ef")) and
            all(p not in w+w[:4] for p in ("ef1","1ef","ef0ef")))


def test(L,count):
    words=["".join(t) for t in product("01ef",repeat=L)
           if t.count("e")+t.count("f")==count and regular("".join(t))]
    if not words:
        return 0,0,0,np.inf
    ids={w:i for i,w in enumerate(words)}
    n=len(words)
    H=np.zeros((n,n),complex)
    # Form the high consistency rows, keyed by outside word.
    rows={}
    for i,w in enumerate(words):
        z=w+w[:4]
        H[i,i]=220*(count-2*z[:L+1].count("ef"))+16/9*z[:L+1].count("ef")
        for j in range(L):
            a=z[j:j+2]
            b=z[j:j+3]
            if b=="f0e":
                H[i,i]+=1
            if a in cwords:
                k=cwords.index(a)
                for s,y in zip(cwords+dwords,np.r_[cd[:,k],R[:,k]]):
                    t=put(w,j,s)
                    if t in ids:
                        H[ids[t],i]+=y
                if b[2]=="f":
                    rows.setdefault((j,"u",put(w,j,"***")),[]).append((i,u[k]))
            if a in dwords:
                k=dwords.index(a)
                for s,y in zip(cwords+dwords,np.r_[R.conj().T[:,k],dc[:,k]]):
                    t=put(w,j,s)
                    if t in ids:
                        H[ids[t],i]+=y
                if w[j-1]=="e":
                    rows.setdefault((j,"v",put(w,j-1,"***")),[]).append((i,v[k]))
    assert np.allclose(H,H.conj().T)
    A=np.zeros((len(rows),n),complex)
    for j,row in enumerate(rows.values()):
        for i,y in row:
            A[j,i]=y.conjugate()
    pinned=[i for i,w in enumerate(words) if templates(w)]
    assert np.max(abs(A[:,pinned]),initial=0)<1.e-12
    free=[i for i in range(n) if i not in pinned]
    Q=null_space(A[:,free],rcond=1.e-11) if rows else np.eye(len(free))
    assert np.max(abs(H[np.ix_(pinned,pinned)]),initial=0)<1.e-11
    assert np.max(abs(H[np.ix_(pinned,free)]@Q),initial=0)<1.e-10
    small=np.inf
    if Q.shape[1]:
        K=Q.conj().T@H[np.ix_(free,free)]@Q
        small=eigvalsh(K,subset_by_index=[0,0])[0]
        assert small>8/9-1.e-9
    return n,Q.shape[1]+len(pinned),len(pinned),small


if __name__=="__main__":
    print("L regular after_contacts templates min_complement")
    for L in (5,6):
        data=np.array([test(L,k) for k in range(L+1)])
        print(L,*map(int,data[:,:3].sum(axis=0)),f"{data[:,3].min():.8f}",flush=True)
