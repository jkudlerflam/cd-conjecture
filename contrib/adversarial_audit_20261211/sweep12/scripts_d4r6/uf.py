import numpy as np, numba as nb, itertools
@nb.njit(cache=True)
def find(par,x):
    r=x
    while par[r]!=r: r=par[r]
    while par[x]!=r:
        n=par[x];par[x]=r;x=n
    return r
@nb.njit(cache=True)
def comps(rep,L,pbc):
    # rep: 16-array, rep[p]=class id; union x,y when a bond config p replaced by q with same class
    N=4**L; par=np.arange(N)
    for x in range(N):
        for i in range(L if pbc else L-1):
            j=(i+1)%L
            a=(x//4**(L-1-i))%4; b=(x//4**(L-1-j))%4
            p=4*a+b
            for q in range(16):
                if q!=p and rep[q]==rep[p]:
                    na=q//4; nb_=q%4
                    y=x+(na-a)*4**(L-1-i)+(nb_-b)*4**(L-1-j)
                    ra=find(par,x); rb=find(par,y)
                    if ra!=rb:
                        if ra<rb: par[rb]=ra
                        else: par[ra]=rb
    for x in range(N): par[x]=find(par,x)
    return par
def idx(w,L): return int(w.ljust(L,'0'),4)
