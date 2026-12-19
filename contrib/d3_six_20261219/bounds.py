"""Real and complex ball check of the intercell part of (4)."""
from flint import arb, acb, acb_mat, ctx
from itertools import combinations
from functools import lru_cache
from series import Cluster, np, kron, I
from moves import X,Y,Z

ctx.prec = max(ctx.prec, 106)
ball = np.vectorize(acb,otypes=[object])
b,d = arb(3)/4,arb(7)/25
adj = lambda x:x.conj().T


def frob(M):
    return sum(abs(x)**2 for x in M.flat).sqrt()


def average(M):
    return np.trace(M).real/len(M)


def target():
    H = ball(kron(Z,I,I,I))*b-ball(kron(I,I,I,Z))*d
    for j in range(3):
        H += ball(kron(*([I]*j+[X,Y]+[I]*(2-j))))
    even = [i for i in range(16) if i.bit_count()%2==0]
    eig,V = acb_mat(H[np.ix_(even,even)].tolist()).eig(right=True,algorithm="rump")
    m = min(range(8),key=lambda i:float(eig[i].real))
    E = eig[m].real
    assert all(v.real-E>arb("0.27") for i,v in enumerate(eig) if i!=m)
    col = ball(np.zeros(16))
    col[even] = [V[i,m] for i in range(8)]
    col /= frob(col)
    other = ball(kron(Z,X,I,I))@col
    return np.column_stack((col,other)),E


def ground(n):
    mat = acb_mat(n+2,n+2)
    for j,t in enumerate([b]+[1]*(n-1)+[d]):
        mat[j,j+1],mat[j+1,j] = t,t
    vals = mat.eig(algorithm="rump")
    pos = [v.real for v in vals if v.real>0]
    assert len(pos)==(n+2)//2
    return -sum(pos)


basis,E = target()
energies = {n:ground(n) for n in range(2,7)}
assert E.overlaps(energies[4])


class Proof(Cluster):
    def __init__(self,j):
        super().__init__(j)
        self.P = kron(*([basis]*j))
        self.signs = [np.array([(-1)**(k>>i&1) for k in self.idx],
                               dtype=int)[:,None] for i in range(4*j)]
        self.diag = sum(self.signs)
        z = adj(basis)@ball(kron(Z,Z,Z,Z))@basis
        x = adj(basis)@ball(kron(Z,X,I,I))@basis
        y = adj(basis)@ball(kron(Z,Z,X,I))@basis
        self.ops = [kron(*([z]*r+[op]+[ball(I)]*(j-1-r)))
                    for r in range(j) for op in (x,y)]

    @lru_cache(None)
    def layout(self,s):
        n = 4*self.j
        lengths = [4+i-j for i,j in zip((*s,0),(0,*s))]
        bonds = set()
        diag = ball(np.zeros((2**n,1)))-self.j*E
        pos = n
        for m in lengths:
            diag += self.signs[pos-1]*b-self.signs[pos-m]*d
            pos -= m
            bonds.update(range(pos,pos+m-1))
        gap = sum(energies[l]-E for l in lengths) if any(s) else arb("0.27")
        assert gap>arb("0.002"), (s,gap)
        return sorted(bonds),diag,gap

    def spin(self,s,V,op):
        out = np.full_like(V,acb(0))
        for k in self.layout(s)[0]:
            a = V[self.idx^(3<<k)]
            if op!="XX":
                a = a*(self.signs[k+int(op=="YX")]*acb(0,-1))
            out += a
        return out

    def solve(self,s,F,error):
        # Error in the source is in Frobenius norm.
        P = self.P
        _,diag,gap = self.layout(s)
        v = ball(self.resolvent(s,F.astype(complex)))
        defect = self.spin(s,v,"XY")+diag*v-F
        if not any(s):
            defect += P@(adj(P)@(v+F))
        return v,(frob(defect)+error)/gap

    def extract(self,M,error):
        out = [arb(0) for _ in range(5)]  # B C D F H'
        pairs = {(1,2):0,(1,4):1,(1,3):2,(0,2):3,(0,3):4}
        for i,j in combinations(range(2*self.j),2):
            if j//2==i//2:
                continue
            index = pairs.get((i%2,j-2*(i//2)))
            A = acb(0,1)*self.ops[i]@self.ops[j]
            a = average(A@M)+arb(0,error.upper())
            if index is None:
                assert a.contains(0)
            else:
                out[index] += a
        return out

    def verify(self,p,q):
        g = -p*p
        P,o = self.P,self.zero
        n = 4*self.j
        def W(s,v):
            return (v*self.diag)*p+self.spin(s,v,"XX")*q
        WP = W(o,P)
        e1 = average(adj(P)@WP)
        w = n*p+len(self.layout(o)[0])*abs(q)+abs(e1)
        U = {o:WP-P*e1,**{s:P for s in self.steps}}
        L = {s:self.solve(s,f,arb(0)) for s,f in U.items()}
        YP = self.spin(o,P,"YX")
        M2 = g*(adj(P)@YP)
        delta = arb(0)
        for s,(v,r) in L.items():
            M2 -= adj(U[s])@v
            delta += frob(U[s])*r
        e2 = average(M2)+arb(0,delta.upper())
        Q = {o:(YP*g,arb(0))}  # R annihilates the omitted e2*P
        M4 = np.full((2**self.j,)*2,acb(0),dtype=object)
        error = arb(0)
        for s,(v,r) in L.items():
            M4 += adj(v)@(self.spin(s,v,"YX")*g-v*e2)
            error += r*(2*frob(v)+r)*(abs(e2)+n*abs(g))
            a,h = Q.get(s,(0,0))
            Q[s] = a-W(s,v)+v*e1,h+w*r
            for step in self.steps:
                t = tuple(i+j for i,j in zip(s,step))
                a,h = Q.get(t,(0,0))
                Q[t] = a-v,h+r
        for s,(F,h) in Q.items():
            v,r = self.solve(s,F,h)
            M4 -= adj(F)@v
            error += h*frob(v)+(frob(F)+h)*r
        print("gaps",self.j,"p",p,"q",q,"matrix error",error.upper(),flush=True)
        return self.extract(M4,error)


def endpoints():
    two,three = Proof(2),Proof(3)
    results = []
    for p,q in [(arb(0),0),(arb(1)/64,0),(arb(1)/64,1)]:
        m = two.verify(p,q)
        n = three.verify(p,q)
        diff = [b-a for a,b in zip(m,n)]
        print("p",p,"q",q,"B C D F H",*diff)
        results.append(diff)
    return results


def tune(rows,p):
    a,b,c = rows
    def value(i):
        return a[i]+(b[i]-a[i])*(64*p)**2
    u = value(0)-value(4)
    v = c[0]-b[0]-c[4]+b[4]
    assert u<0 and v>0
    q = (-u/v).sqrt()
    C = a[1]
    H = value(4)+(c[4]-b[4])*q*q
    D,F = (c[i]*64*p*q for i in (2,3))
    assert H>0 and C<0 and D<0 and F<0
    r = (D*F-C*C-H*H)/(2*C*H)
    assert abs(r)<1, (p,q,r)
    L = ((F-D)**2+4*(H+C)**2).sqrt()
    R = ((F-D)**2+4*(H-C)**2).sqrt()
    speeds = [-2*(F+D-L),-2*(F+D+L),2*(F+D-R),2*(F+D+R),
              -8*C*H*(1-r*r)/(D+F)]
    assert all(v*s>0 for v,s in zip(speeds,(1,1,-1,1,-1)))
    return q,C,H,D,F,r,speeds


if __name__=="__main__":
    rows = endpoints()
    q,C,H,D,F,r,speeds = tune(rows,arb(1)/64)
    print("q C H D F cosine",q,C,H,D,F,r)
    print("slopes at 0, pi, interior",*speeds)
    for i in range(128):
        p = arb("0.0145")+arb(2*i+1,1)*3/512000
        q,C,H,D,F,r,speeds = tune(rows,p)
        assert arb("0.319")<q and q<arb("0.321")
    print("0.0145 <= p <= 0.016 verified in 128 boxes")
