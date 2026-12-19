"""Fourth order in wall exchange on up to three open gaps."""
from functools import lru_cache,reduce
import numpy as np

X = np.array([[0,1],[1,0]],float)
Z = np.diag([1.,-1.])
Y = 1j*X@Z
I = np.eye(2)
kron = lambda *args:reduce(np.kron,args)


class Terms:
    def __init__(self,n,b,d,T=I):
        self.T=T
        self.n,self.b,self.d = n,b,d
        s,u = self.chain(n)
        self.e = s[0]
        assert np.isclose(s[1],s[0]) and n==4
        self.P = u[:,:2]

    @lru_cache(None)
    def chain(self,l):
        H = self.b*np.kron(Z,np.eye(2**(l-1)))-self.d*np.kron(np.eye(2**(l-1)),Z)
        for j in range(l-1):
            H = H+kron(np.eye(2**j),X,Y,np.eye(2**(l-2-j)))
        return np.linalg.eigh(H)

    def resolvent(self,word,q,regular=False,signed=False):
        l = [self.n+a-b for a,b in zip((*word,0),(0,*word))]
        R = q.reshape([2**k for k in l]+[-1])
        w = -len(l)*self.e
        columns = []
        for i,k in enumerate(l):
            s,u = self.chain(k)
            columns.append(u)
            w = w+s.reshape([1]*i+[2**k]+[1]*(len(l)-i))
            R = np.moveaxis(np.tensordot(u.conj().T,R,axes=(1,i)),0,i)
        if not any(word):
            w[np.abs(w)<1.e-8] = 1 if regular else np.inf
        assert np.min(np.abs(w) if signed else w)>0
        R = R/w
        for i,u in enumerate(columns):
            R = np.moveaxis(np.tensordot(u,R,axes=(1,i)),0,i)
        return R.reshape(q.shape)

    def step(self,x,c,z):
        r=next(i for i,t in enumerate(z) if t)
        y=self.n*(r+1)+c[r]-int(z[r]<0)
        T=self.T if z[r]>0 else self.T.conj().T
        return np.tensordot(T,x.reshape(2**y,2,-1),axes=(1,1)).transpose(1,0,2).reshape(x.shape)
    def sector(self,j):
        p = kron(*([self.P]*j))
        one = {}
        for i in range(j-1):
            for s in (-1,1):
                c = tuple(s*int(i==r) for r in range(j-1))
                one[c] = self.resolvent(c,self.step(p,[0]*len(c),c))
        # Group all paths with the same middle configuration after two moves.
        mid = {}
        for i,x in one.items():
            for j2 in one:
                k = tuple(a+b for a,b in zip(i,j2))
                mid[k] = mid.get(k,0)+self.step(x,i,j2)
        a = 0
        for k,x in mid.items():
            a = a-x.conj().T@self.resolvent(k,x)
        return a-np.eye(a.shape[0])*np.trace(a)/a.shape[0]

    def labels(self,j):
        # Physical x2 and x3 in the ground doublet, in ordered spin coordinates.
        u = self.P
        z = (u.conj().T@kron(Z,Z,Z,Z)@u).astype(complex)
        x = u.conj().T@kron(Z,X,I,I)@u
        y = u.conj().T@kron(Z,Z,X,I)@u
        v = []
        for i in range(j):
            for f in (x,y):
                v.append(kron(*([z]*i+[f]+[I]*(j-i-1))))
        return v

    def show(self,j,A):
        v = self.labels(j)
        for i,x in enumerate(v):
            for r,y in enumerate(v[i+1:],i+1):
                M = 1j*x@y
                a = (A@M).trace()/len(A)
                if abs(a)>1.e-7:
                    print(i,r,"%.10g"%a.real,end=" / ")
                A = A-a*M
        print("err %.3g"%np.linalg.norm(A))

    def report(self):
        two = self.sector(2)
        three = self.sector(3)-np.kron(two,I)-np.kron(I,two)
        print(self.b,self.d)
        self.show(2,two)
        self.show(3,three)
        self.show(3,three+np.kron(two,I))

if __name__=="__main__":
    Terms(4,1.,.4,I+1j*Z).report()
