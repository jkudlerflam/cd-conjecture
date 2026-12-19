"""Signed connected components for the alternative five-letter penalties."""
from collections import Counter, defaultdict
from gates import changes, edges, necklaces, price, put, regular, runs, C, D

SWITCHES=(("BW","WA",-1),("AA","BB",-1))


def component(start,selected):
    vec={start:1}
    queue=[start]
    for x in queue:
        if any(p in selected for _,p in edges(x)):
            return {}
        for w,s in changes(x,SWITCHES):
            if w not in vec:
                queue.append(w)
                vec[w]=s*vec[x]
            elif vec[w]!=s*vec[x]:
                return {}
    return vec


def inverse(x,move,pairs,selected):
    out=defaultdict(float)
    for y,u in changes(x,move):
        v=component(y,selected)
        if not v:
            continue
        cost=sum(p in pairs for z in v for _,p in edges(z))
        assert cost>0
        for z,a in v.items():
            for w,b in changes(z,move):
                if regular(w):
                    out[w]+=u*a*b/cost
    return out


def check(x):
    bare=sum(8/(k-1) for _,k,l,r in runs(x) if k%2==0 and l in D and r in D)
    j=sum(x[i-1] in "01W" and x[(i+2)%len(x)]!="B"
          for i,p in edges(x) if p=="0W")
    # Use unnormalized charges, unit amplitude for the BA triggers.
    inputs=["AW","0A","0B","A1","B1","1W"]
    want=defaultdict(float)
    want[x]=bare
    for i,p in edges(x):
        if p in inputs and x[i-1] not in C and x[(i+2)%len(x)] not in C:
            for q in inputs:
                w=put(x,i,q)
                if regular(w):
                    want[w]+=1
    got=inverse(x,[("WW","AA",4)]+[(p,"BA",1) for p in inputs],
                {"AA","BB","BA"},{"AB"})
    err=max(abs(got[w]-want[w]) for w in got.keys()|want.keys())
    assert err<1e-10,(x,got,want)
    near=inverse(x,[("0W","BW",1)],{"BW"},{"AA","AB","BA","BB"})
    near[x]-=j
    assert all(a==0 for a in near.values()),(x,near)
    return err


if __name__=="__main__":
    for n in range(5,9):
        errs=[check(x) for x in necklaces(n)]
        print(n,len(errs),max(errs))
    for k in range(2,17):
        x="0"+"W"*k+"0"
        c=component(put(x,1,"AA"),{"AB"})
        g=inverse(x,[("WW","AA",4)],{"AA","BB","BA"},{"AB"})
        assert len(c)==3*k-4
        print("bare",k,len(c),round(g[x],10))
        for u,v in [("0A","0"),("0","B0"),("0A","B0")]:
            check(u+"W"*k+v)
        if k>4:
            check("W"*k)
