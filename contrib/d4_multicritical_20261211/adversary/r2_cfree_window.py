import numpy as np
from r2_sw_period2 import coeffs
def bands(c,K):
    e=np.exp(1j*K)
    hAA=c['eA']+np.conj(c['tAA'])*e+c['tAA']/e
    hBB=c['eB']+np.conj(c['tBB'])*e+c['tBB']/e
    hAB=np.conj(c['tAB'])+c['tBA']/e
    H=np.array([[hAA,hAB],[np.conj(hAB),hBB]])
    return np.linalg.eigvalsh(H)
def window(par,frac=0.6,nm=600,nk=4000):
    c=coeffs(par)
    Ks=np.linspace(-np.pi,np.pi,nk,endpoint=False)
    E=np.array([bands(c,K) for K in Ks])
    lo,hi=E.min(),E.max()
    mus=np.linspace(lo,lo+frac*(hi-lo),nm)[1:]
    nf=[]
    for mu in mus:
        s=np.sign(E-mu)
        n=sum(np.sum(s[:,b]!=np.roll(s[:,b],1)) for b in range(2))
        nf.append(n)
    nf=np.array(nf)
    return np.mean(nf>=4), np.max(nf)
if __name__=="__main__":
  dl=3/16
  for name,p in [('uniform',(dl,dl,1,-1,1,1)),('r=0.8',(dl,0.8*dl,1,-0.8,1,1)),('r=0.6',(dl,0.6*dl,1,-0.6,1,1)),
                 ('Je=1.2,de=do/1.2',(dl,dl/1.2,1,-1,1,1.2)),('Jo=1.2,Je=1, do=dl,de=1.2dl',(dl,1.2*dl,1,-1,1.2,1)),
                 ('Je=0.8,de=1.25do',(dl,dl*1.25,1,-1,1,0.8)),('Je=0.9,de=do/0.9',(dl,dl/0.9,1,-1,1,0.9))]:
      print(name, window(p))
