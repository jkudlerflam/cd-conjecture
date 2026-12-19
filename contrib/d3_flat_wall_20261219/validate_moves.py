"""Arb residual and Pauli coefficient checks for qutrit wall exchange."""
from functools import lru_cache
from itertools import combinations, product
from flint import acb, arb, acb_mat, ctx
import numpy as np
from moves import Terms, I, X, Y, Z, kron

ctx.prec = 92
b,d = arb(1),arb(2)/5
ball = np.vectorize(acb,otypes=[object])
adj = lambda x:x.conj().T


@lru_cache(None)
def spin4(level=0):
    """Construct a verified doublet of the length-four spin gap."""
    h = ball(kron(Z,I,I,I))-ball(kron(I,I,I,Z))*d
    for j in range(3):
        h += ball(kron(*([I]*j+[X,Y]+[I]*(2-j))))
    even = [j for j in range(16) if j.bit_count()%2 == 0]
    ev,Q = acb_mat(h[np.ix_(even,even)].tolist()).eig(right=True,algorithm="rump")
    order = sorted(range(len(ev)),key=lambda k:float(ev[k].real))
    assert all(ev[i].real<ev[j].real for i,j in zip(order,order[1:]))
    i = order[level]
    u = ball(np.zeros(16))
    u[even] = [Q[k,i] for k in range(8)]
    u /= sum(abs(t)**2 for t in u).sqrt()
    v = ball(kron(Z,X,I,I))@u
    return np.column_stack([u,v]),ev[i].real


def frequencies(m):
    h = acb_mat(m+2,m+2)
    for i,x in enumerate([b]+[1]*(m-1)+[d]):
        h[i,i+1],h[i+1,i] = x,x
    values = h.eig(algorithm="rump")
    return [z.real for z in values if z.real>0]


P,E = spin4()
e0 = {}
for m in range(2,7):
    freq = frequencies(m)
    assert len(freq)==(m+2)//2
    e0[m] = -sum(freq)
    if m==4:
        assert E.overlaps(e0[m]) and min(freq)*2>arb("0.4")


@lru_cache(None)
def trial(level):
    T = Terms(4,1.,.4,I+1j*Z)
    if level:
        T.e = float(spin4(level)[1])
    return T


U = (acb(1,1),acb(1,-1))


def lengths(x):
    return [4+a-b for a,b in zip((*x,0),(0,*x))]


def step(v,x,y,hop=U):
    i = next(j for j,t in enumerate(y) if t)
    j = 4*(i+1)+x[i]-int(y[i]<0)
    a = v.reshape(2**j,2,-1).copy()
    for spin,u in enumerate(hop):
        a[:,spin,:] *= u.conjugate() if y[i]<0 else u
    return a.reshape(v.shape)


@lru_cache(None)
def permutations(x,level):
    _,energy = spin4(level)
    gaps = lengths(x)
    n = sum(gaps)
    idx = np.arange(2**n)
    diag = [arb(0)]*len(idx)
    flips = []
    j = 0
    for l in gaps:
        left = 1<<(n-j-1)
        right = 1<<(n-j-l)
        for i in range(len(idx)):
            diag[i] += (-b if i&left else b)+(d if i&right else -d)
        for k in range(j,j+l-1):
            a = 1<<(n-k-2)
            # Output bit k+1 is 0 for -i and 1 for +i.
            flips.append((idx^(3*a),[acb(0,1 if i&a else -1) for i in range(len(idx))]))
        j += l
    return np.array([[acb(t-len(gaps)*energy)] for t in diag],dtype=object),flips


def apply(x,v,p,level):
    diag,flips = permutations(x,level)
    ans = v*diag
    for j,s in flips:
        ans += v[j]*np.array(s,dtype=object)[:,None]
    if not any(x):
        ans += p@(adj(p)@v)
    return ans


def frob(x):
    return sum(abs(y)**2 for y in x.flat).sqrt()


@lru_cache(None)
def spectrum(n):
    freq = frequencies(n)
    assert len(freq)==(n+2)//2
    return [sum(a*b for a,b in zip(freq,s))
            for s in product((-1,1),repeat=len(freq))]


@lru_cache(None)
def check_distance(x,level):
    energy = spin4(level)[1]
    zeros = 0
    for values in product(*(spectrum(n) for n in lengths(x))):
        gap = sum(values)-len(values)*energy
        if not any(x) and all(v.overlaps(energy) for v in values):
            zeros += 1
        else:
            assert abs(gap)>arb("0.006"), (x,level,gap)
    assert zeros==int(not any(x))


def solve(x,f,p,level):
    if level:
        check_distance(x,level)
        gap = arb("0.006")
    elif any(x):
        gap = sum(e0[n]-E for n in lengths(x))
        assert gap>arb("0.006")
    else:
        gap = arb("0.4")
    q = trial(level).resolvent(x,f.astype(complex),regular=True,signed=bool(level))
    v = ball(q)
    return v,frob(apply(x,v,p,level)-f)/gap,gap


def block(k,hop=U,level=0):
    P,_ = spin4(level)
    assert all(u.real**2+u.imag**2 <= 2 for u in hop)
    norm = arb(2).sqrt()
    p = kron(*([P]*k))
    zero = (0,)*(k-1)
    V,mids = {},{}
    for i in range(k-1):
        for s in (1,-1):
            x = tuple(s*int(r==i) for r in range(k-1))
            V[x] = solve(x,step(p,zero,x,hop),p,level)
    for x,(u,r,g) in V.items():
        for y in V:
            z = tuple(a+b for a,b in zip(x,y))
            F,delta = mids.get(z,(0,0))
            mids[z] = (F+step(u,x,y,hop),delta+norm*r)
    M = np.zeros((2**k,2**k),dtype=object)
    error = arb(0)
    for z,(F,delta) in mids.items():
        v,r,g = solve(z,F,p,level)
        M -= adj(F)@v
        error += delta*frob(v)+(frob(F)+delta)*(r+delta/g)
    print("gaps",k,"Frobenius error upper bound",error.upper(),flush=True)
    assert error<arb("0.01")
    return M,error


def labels(k,level=0):
    P,_ = spin4(level)
    z = adj(P)@ball(kron(Z,Z,Z,Z))@P
    a = adj(P)@ball(kron(Z,X,I,I))@P
    c = adj(P)@ball(kron(Z,Z,X,I))@P
    return [kron(*([z]*j+[op]+[ball(I)]*(k-1-j)))
            for j in range(k) for op in (a,c)]


def check(k,M,error,expected):
    x = labels(k)
    for i,j in combinations(range(2*k),2):
        t = adj(acb(0,1)*x[i]@x[j])
        v = np.trace(t@M)/len(M)
        goal = arb(expected.get((i,j),0))
        assert abs(v-goal)+error<arb("0.02"), (i,j,v,error)
        if (i,j) in expected:
            print(i,j,"%.8f"%float(v.real),"+/- 0.02 about",goal.str(8))


if __name__=="__main__":
    print("gap four",E)
    M,e = block(2)
    check(2,M,e,{(0,1):"-969.121",(2,3):"-834.167"})
    N,f = block(3)
    N = N-np.kron(M,ball(I))-np.kron(ball(I),M)
    check(3,N,f+2*arb(2).sqrt()*e,{(1,3):"26.371",(1,4):"103.206",
                                    (2,3):"110.548",(2,4):"365.946"})
