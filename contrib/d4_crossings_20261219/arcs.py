"""Finite sections of a scalar interval and its half-circle comparison."""
import numpy as np


def section(n,h):
    if n==0:
        return 0.,0.
    x=np.arange(n)
    C=(h/(2*np.pi))*np.sinc((x[:,None]-x)*h/(2*np.pi))
    vals=np.linalg.eigvalsh(C)
    assert vals.min()>-1.e-12 and vals.max()<1+1.e-12
    vals=np.clip(vals,0.,1.)
    def ent(v):
        return -np.dot(v,np.log(np.maximum(v,1.e-99)))
    return ent(vals)+ent(1-vals),np.sum(np.sqrt(vals*(1-vals)))


if __name__=="__main__":
    print("ell  max |S-S*|  max |B-B*|")
    for n in (16,32,64,128,256):
        errors=[]
        for ratio in (.2,.06,.001,1/np.sqrt(n),3/n,.47/n,1/n**2):
            m=round(n*ratio)
            errors.append(np.abs(np.subtract(section(n,ratio*np.pi),
                                             section(m,np.pi))))
        print(n,"%.5f %.5f"%tuple(np.max(errors,axis=0)))
