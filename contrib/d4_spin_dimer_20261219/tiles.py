"""Exhaustive cyclic consistency and second return. Standard library only."""
from collections import defaultdict


def pair(w,i):
    return w[i]+w[(i+1)%len(w)]


def put(w,i,p):
    a=list(w)
    a[i],a[(i+1)%len(w)]=p
    return "".join(a)


bad={"AA","BB","BA"}
source={"B1":"AA","1A":"BB"}
release={"0A":"B1","B1":"0A"}


def words(n,w=""):
    if len(w)==n:
        if w[-1]+w[0] not in bad:
            yield w
        return
    for a in "01AB":
        if not w or w[-1]+a not in bad:
            yield from words(n,w+a)


def moves(w):
    for i in range(len(w)):
        if (p:=pair(w,i)) in release:
            y=put(w,i,release[p])
            if all(pair(y,k%len(w)) not in bad for k in (i-1,i,i+1)):
                yield y


def singles(w):
    return w.count("A")+w.count("B")-2*(w+w[0]).count("AB")


def run(n):
    # Each emitted word forces equality of all preimages at its charged bonds.
    # A missing preimage forces all of them to zero.
    pre=defaultdict(dict)
    zero=[]
    legal=set(words(n))
    for w in legal:
        if not singles(w):
            zero.append(w)
        for i in range(n):
            if (p:=pair(w,i)) in source:
                z=put(w,i,source[p])
                assert i not in pre[z]
                pre[z][i]=w
    touched=set()
    killed=set()
    adj=defaultdict(set)
    for z,d in pre.items():
        links=set(d.values())
        charge=sum(pair(z,j) in bad for j in range(n))
        assert len(d)<=charge
        if len(d)<charge:
            killed.update(links)
        if len(links)>1 or len(d)<charge:
            touched.update(links)
        for w in links:
            adj[w].update(links)

    def propagate(S):
        stack=list(S)
        while stack:
            w=stack.pop()
            for x in adj[w]-S:
                S.add(x)
                stack.append(x)
        return S

    pinned=propagate(killed | {w for w in legal if singles(w)})
    ground=legal-pinned
    guarded={w for w in zero if "1A" not in w+w[0] and "B1" not in w+w[0]}
    assert ground==guarded
    assert not (guarded&touched)
    released=defaultdict(set)
    templates=0
    for w in guarded:
        images=list(moves(w))
        assert len(images)==len(set(images))
        pairs=(w+w[0]).count("AB")
        shared=sum((w+w[:4]).startswith("AB0AB",i) for i in range(n))
        assert len(images)==pairs-shared
        if shared==0:
            templates+=1
        for y in images:
            assert y in legal and y not in touched and singles(y)==2
            released[y].add(w)
    assert all(len(v)==1 for v in released.values())
    print(n,len(legal),len(guarded),len(released),templates)


if __name__=="__main__":
    print("L regular guarded released disjoint")
    for n in range(7,12):
        run(n)
