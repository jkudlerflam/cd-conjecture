"""Finite XX and odd Ising comparisons of the two qubit prescriptions."""
import numpy as np
from filter_check import weight,etas


def responses(L,m):
    assert L%2==0 and 0<m<L//2
    q=2*np.pi*m/L
    t=(np.arange(m)+.5-m/2)*2*np.pi/L
    gaps=4*np.sin(q/2)*np.cos(t)
    amp=2*np.sin(t)*np.cos(q/2)
    smooth=4*q*etas(L,q)[0]
    cutoff=4*q*max(q**.5,(L*q)**(-.25))
    retained=gaps>=cutoff
    raw=12/m*((amp/gaps)**2).sum()
    new=12/m*((amp[retained]/gaps[retained])**2).sum()
    old=12/m*((amp**2)@weight(gaps,smooth))
    x=2*np.pi*m/(L+1)
    kink=4*np.sin(x/2)**2/(np.hypot(.5-np.cos(x),np.sin(x))+.5)
    kept=kink>=5*x*max(x**.5,((L+1)*x)**(-.25))
    print(L,m,"%.7f %.7f %.7f"%(raw,old,new),retained.sum(),int(kept))
    return raw,new


if __name__=="__main__":
    print("L m XX_unfiltered XX_smooth XX_sharp passed kink_at_L+1")
    for L in (64,128,256,512,1024,2048,4096):
        for m in (2,4,8,16):
            a,b=responses(L,m)
            if L>=256 and 4<=m<=8:
                assert a==b
            if m==2:
                assert b==0.
