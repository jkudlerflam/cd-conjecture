"""Floating-point full cluster check. All outputs use the ordered spin list."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"d3_flat_wall_20261219"))
import numpy as np
from moves import I, Terms, kron


class Cluster(Terms):
    def __init__(self,j,b=.75,d=.28):
        super().__init__(4,b,d)
        self.j = j
        self.P0 = kron(*([self.P]*j))
        self.zero = (0,)*(j-1)
        self.steps = [tuple(s*int(i==r) for r in range(j-1))
                      for i in range(j-1) for s in (1,-1)]
        self.ops = self.labels(j)
        self.idx = np.arange(2**(4*j))
        self.Z = np.array([4*j-2*z.bit_count() for z in self.idx])[:,None]

    def inner(self,x,y):
        return x.conj().T@y

    def mean(self,M):
        return np.trace(M).real/len(M)

    def bit(self,c,M,yx=False):
        cuts = {4*(self.j-1-j)-a-1 for j,a in enumerate(c)}
        out = np.zeros_like(M)
        for i in range(4*self.j-1):
            if i in cuts:
                continue
            t = M[self.idx^(3<<i)]
            if yx:
                t = t*(-1j*(1-2*((self.idx>>(i+1))&1)))[:,None]
            out += t
        return out

    def extract(self,M):
        out = np.zeros(6)
        res = M-self.mean(M)*np.eye(len(M))
        labels = {(1,0):1,(1,2):2,(1,1):3,(0,1):4,(0,2):5}
        for i,u in enumerate(self.ops):
            for k,w in enumerate(self.ops[i+1:],i+1):
                v = 1j*u@w
                c = self.mean(M@v)
                key = (i%2,k-i-1)
                if key in labels:
                    out[labels[key]] += c
                elif key==(0,0):
                    out[0] += c
                else:
                    assert abs(c)<1e-5,(i,k,c)
                res -= c*v
        assert np.linalg.norm(res)<1.e-4,np.linalg.norm(res)
        return out

    def series(self,p,q,g2,g3=0.,g4=0.):
        # Schur complement, with all lower scalar energy shifts.
        v = self.P0
        o = self.zero
        def W(c,f):
            return p*self.Z*f+q*self.bit(c,f)
        def Y(f):
            return self.bit(o,f,True)
        e1 = self.mean(self.inner(v,W(o,v)))
        U = {o:W(o,v)-e1*v}
        U.update({s:v for s in self.steps})
        X = {s:self.resolvent(s,f) for s,f in U.items()}
        M2 = g2*self.inner(v,Y(v))-sum(self.inner(U[s],X[s]) for s in X)
        e2 = self.mean(M2)
        UX = {}
        for s,f in X.items():
            UX[s] = UX.get(s,0)+W(s,f)-e1*f
            for k in self.steps:
                z = tuple(a+b for a,b in zip(s,k))
                UX[z] = UX.get(z,0)+f
        mix = self.inner(X[o],Y(v))
        mix = mix+mix.conj().T
        M3 = (g3*self.inner(v,Y(v))-g2*mix
              +sum(self.inner(X[s],UX[s]) for s in X))
        UX[o] -= g2*Y(v)-e2*v
        M4 = (g4*self.inner(v,Y(v))-g3*mix
              +sum(self.inner(f,g2*self.bit(s,f,True)-e2*f) for s,f in X.items())
              -sum(self.inner(f,self.resolvent(s,f)) for s,f in UX.items()))
        return np.stack([self.extract(M) for M in (M2,M3,M4)])


def infinite(clusters,p,q,g3=0.,g4=0.):
    a,b,c = [t.series(p,q,-p*p,g3,g4) for t in clusters]
    return c-b


if __name__=="__main__":
    p = 1/64
    clusters = [Cluster(j) for j in (1,2,3)]
    a,b = [infinite(clusters,p,q) for q in (0.,1.)]
    print("A B C D F H")
    for q,m in enumerate([a,b]):
        print("q",q)
        print(m)
    u,v = [m[-1,1]-m[-1,5] for m in (a,b)]
    q = np.sqrt(-u/(v-u))
    g3 = -infinite(clusters,p,q)[1,0]
    g4 = np.diff(infinite(clusters,p,q,g3)[2,[0,2]])[0]
    data = infinite(clusters,p,q,g3,g4)
    print("p q g2 g3 g4",p,q,-p*p,g3,g4)
    print(data)
    A,B,C,D,F,H = data[-1]
    assert np.max(abs(data[:2]))<1e-6
    assert abs(A-C)+abs(B-H)<1e-6
    x = (D*F-C*C-H*H)/(2*C*H)
    print("interior cosine",x)
    assert abs(x)<1
