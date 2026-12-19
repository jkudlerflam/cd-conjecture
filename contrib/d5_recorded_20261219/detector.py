"""Exhaust all possible overlaps of a six-letter tile and one record block."""
from itertools import product
from gates import C,D,HARD

BAD=HARD|{"AA","BB","BA"}
TILE="1AWWB0"


def compatible(a,b,j):
    """Open overlap with regular flanks, tile at zero, block at j."""
    lo,hi=min(j-1,0),max(6,j+5)
    w={i:c for i,c in enumerate(TILE)}
    for i,c in enumerate(a,j):
        if i in w and w[i]!=c:
            return
        w[i]=c
    missing=[i for i in range(lo,hi) if i not in w]
    for labels in product("01ABW",repeat=len(missing)):
        w.update(zip(missing,labels))
        if a in GROUPS[0] and "W" in (w[j-1],w[j+4]):
            continue
        x="".join(w[i] for i in range(lo,hi))
        y=x[:j-lo]+b+x[j+4-lo:]
        if all(p not in x and p not in y for p in BAD):
            yield y[-lo:6-lo],x,y


GROUPS=[("0WWB","W1WB","AW0W","AWW1"),("W0WW","WW1W")]

if __name__=="__main__":
    for group in GROUPS:
        count=0
        for a,b in product(group,repeat=2):
            for j in range(-3,6):
                for out,x,y in compatible(a,b,j):
                    count+=1
                    assert out==TILE,(a,b,j,x,y)
        print(group,"allowed oriented overlaps",count,"changed tiles",0)
