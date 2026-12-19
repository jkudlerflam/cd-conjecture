"""Marker spacing crossover. Exact configuration counts, then floating point."""
from collections import Counter
from itertools import product
from math import log, exp, fsum


def multiplicity(l):
    return 2**max(0,l-6)


def ring(L):
    # Build every candidate set of physical marker starts and its forced sites.
    direct=Counter()
    for mask in product((0,1),repeat=L):
        starts=[i for i,v in enumerate(mask) if v]
        carriers={(i+a)%L for i in starts for a in range(4)}
        guards={(i+a)%L for i in starts for a in (-1,4)}
        if len(carriers)<4*len(starts) or guards&carriers:
            continue
        p=tuple(sorted(b-a for a,b in zip(starts,starts[1:]+[starts[0]+L]))) if starts else ()
        direct[p]+=2**(L-len(carriers)-len(guards))
    tiles=Counter({():2**L})
    def fill(length,seq,count):
        if length==0:
            # Place the origin anywhere in the first tile.
            tiles[tuple(sorted(seq))]+=count*seq[0]
        for l in range(5,length+1):
            fill(length-l,seq+[l],count*multiplicity(l))
    fill(L,[],1)
    assert tiles==direct
    return sum(tiles.values())


def crossover(n,u,N=6000):
    w=0.25
    delta=w/(6*(n+2)**2)
    z=2*w+4*delta
    g={5:0.}
    for l in range(6,N+1):
        g[l]=1/(z-w*w*g[l-1])
    B=n+6
    slope=(g[B+1]-g[B-1])/2
    nu=g[B]-B*slope
    a=0 if u==float('inf') else 1/u
    log2=log(2)
    y=[max(l-6,0)*log2-(nu-g[l]+l*slope)*a for l in g]
    def probs(p):
        return [exp(min(10,x-l*p)) for l,x in enumerate(y,5)]
    lo=max(0,log2-slope*a)
    hi=2.
    for _ in range(60):
        p=(lo+hi)/2
        if fsum(probs(p))>1:
            lo=p
        else:
            hi=p
    q=probs(p)
    assert abs(fsum(q)-1)<1e-12
    mean=fsum(l*v for l,v in enumerate(q,5))
    rate=p+slope*a-log2
    assert rate>0
    # For the omitted tail use g <= 1/w.
    log_tail=-(N+1)*rate-6*log2+(1/w-nu)*a-log(1-exp(-rate))
    assert log_tail<-40
    entropy=p+fsum((nu-g[l]+l*slope)*a*v for l,v in enumerate(q,5))/mean
    return mean,q[B-5],entropy


if __name__=="__main__":
    print("legal words L=5..16",*[ring(j) for j in range(5,17)])
    for n in (3,8):
        print("n =",n,"u     mean spacing   target probability   entropy per site")
        for u in (0.00001,0.001,0.01,0.1,1.,float("inf")):
            print(u,*("%.9f"%x for x in crossover(n,u)))
