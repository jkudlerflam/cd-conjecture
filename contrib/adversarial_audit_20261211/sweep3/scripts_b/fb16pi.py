import numpy as np, sys
sys.argv=['x','0','0']
exec(open('fbown.py').read().split('h=mybond(p)')[0])
h=mybond(p)
for L in [12,16]:
    E={n:bands(h,L,n) for n in (1,2,3)}
    K=L//2
    C=min(E[1][k]+E[2][(K-k)%L] for k in range(L))
    print(L,'E3(pi)',round(E[3][K],5),'e3(pi)',round(E[3][K]/3,5),'C3(pi)',round(C,5),'gap',round(C-E[3][K],4),'E3(0)',round(E[3][0],5),'3E1min',round(3*E[1].min(),5))
