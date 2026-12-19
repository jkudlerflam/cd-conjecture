"""Exact slot checks for the three-source high penalty and two-state walk."""
from tiles import pair,put,words,bad
from collections import defaultdict


def allowed(w):
    s=w+w[:2]
    return all(t not in s for t in ("AB1","1AB","B1A"))


def path(n):
    pre=defaultdict(dict)
    zero=set()
    legal=set(words(n))
    src={"B1":("AA","BA"),"1A":("BB",)}
    for w in legal:
        if allowed(w):
            zero.add(w)
        for i in range(n):
            for t in src.get(pair(w,i),()):
                z=put(w,i,t)
                assert i not in pre[z]
                pre[z][i]=w
    killed=set()
    adj=defaultdict(set)
    for z,d in pre.items():
        charge=sum(pair(z,j) in bad for j in range(n))
        assert charge>=len(d)
        old=set(d.values())
        if charge>len(d):
            killed.update(old)
        elif charge==1:
            continue
        assert not old&zero
        for w in old:
            adj[w].update(old)
    stack=list(killed)
    while stack:
        for w in adj[stack.pop()]-killed:
            killed.add(w)
            stack.append(w)
    assert legal-killed==zero
    hop={"A0":"0B","0B":"A0","A1":"1B","1B":"A1"}

    def marks(w):
        return tuple(i for i in range(n) if pair(w,i)=="AB")

    edges=0
    for w in zero:
        pos=marks(w)
        for i in range(n):
            m=pair(w,i)
            outputs=[]
            if m in hop:
                outputs.append(put(w,i,hop[m]))
            if w[i] in "AB":
                outputs.append(w[:i]+("A" if w[i]=="B" else "B")+w[i+1:])
            for y in outputs:
                if y in zero:
                    assert marks(y)==pos
                    edges+=1
    print(n,len(legal),len(zero),edges)


if __name__=="__main__":
    print("length regular kernel directed_moves")
    for n in range(7,11):
        path(n)
