import numpy as np, sys
sys.argv=['x','0','0']
exec(open('fbown.py').read().split('h=mybond(p)')[0])
def bhbond(U,V,t=1.0):
    h=np.zeros((16,16)); I=lambda a,b:4*a+b
    for a in range(1,4):
        for b in range(3):
            x=t*np.sqrt(a*(b+1)); h[I(a-1,b+1),I(a,b)]-=x; h[I(a,b),I(a-1,b+1)]-=x
    Us=[0,0,U,3*U]
    for a in range(4):
        for b in range(4): h[I(a,b),I(a,b)]+=0.5*(Us[a]+Us[b])+V*a*b
    return h
h=bhbond(2.0,-0.8)
for L,ns in [(16,[1,2,3]),(32,[2,3]),(64,[2])]:
    E1=bands(h,L,1).min()
    for n in ns:
        En=bands(h,L,n); print(L,n,'e_n-e_1',round(En.min()/n-E1,5),'K',int(np.argmin(En)),flush=True)
