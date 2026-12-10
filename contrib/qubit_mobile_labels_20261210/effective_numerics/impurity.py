"""Single minority label in a single-residue background: energy vs J (all T^m momenta).
usage: python impurity.py m den Ls Js kap out.json"""
import sys, json, numpy as np
from multiprocessing import Pool
import fastmodel as fm
m=int(sys.argv[1]); den=int(sys.argv[2]); Ls=[int(x) for x in sys.argv[3].split(',')]
Js=[float(x) for x in sys.argv[4].split(',')]; kap=float(sys.argv[5]); out=sys.argv[6]
def job(L):
    N=L//den; M=fm.Model(L,m,N,m); res=[]
    for dr in range(1,m//2+1):
        c=[0]*m; c[0]=N-1; c[dr]=1
        for J in Js:
            best=min((fm.lowest(M.H(kk,tuple(c),J=J,kap=kap)[0],1)[0],kk) for kk in range(L//m))
            res.append(dict(L=L,N=N,dr=dr,J=J,E=float(best[0]),k=best[1]))
    return res
if __name__=='__main__':
    with Pool(4) as p: R=p.map(job,Ls)
    R=[x for r in R for x in r]
    json.dump(dict(m=m,den=den,kap=kap,data=R),open(out,'w'))
    for x in R: print(x)
