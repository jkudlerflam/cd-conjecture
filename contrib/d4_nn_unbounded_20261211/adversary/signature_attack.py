"""Attack on constructions_walls/SIGNATURE.md single-rail claim |sig(T+T^T)| <= 1 (reflected readout).
Own implementation via time integrals in the eigenbasis (not resolvent algebra):
 x(t) = e^{-(hL+hR)t} |sL,sR>; left reads at site i, right at site j, both time orders, recombine.
 T_ij = -2 * sum over eigenmodes (closed form of the double time integral).
Stress: random PD single-rail carriers, wide potentials, sign-random hops, n up to 12, offsets 0 and 1,
plus 'aligned' control where both readouts are ordered away from the wall on both sides (should give |sig| = n)."""
import numpy as np
rng=np.random.default_rng(5)
def rail(n, pot_scale, hop_scale):
    m=n+1  # sites 0..n, 0 = source next to wall
    h=np.diag(1.0+pot_scale*rng.random(m))
    for a in range(m-1):
        t=hop_scale*rng.uniform(0.05,1)*rng.choice([-1,1]); h[a,a+1]=h[a+1,a]=t
    # make PD
    w=np.linalg.eigvalsh(h).min()
    if w<=0.05: h+= (0.05-w+0.1*rng.random())*np.eye(m)
    return h
def Tmat(hL,hR,readL,readR):
    eL,UL=np.linalg.eigh(hL); eR,UR=np.linalg.eigh(hR)
    nL,nR=len(eL),len(eR)
    # amplitudes in eigenbasis; source both at site 0
    aL=UL[0,:]; aR=UR[0,:]
    # x = R2 |s> : in eigenbasis x_{pq} = aL_p aR_q/(eL_p+eR_q)
    E=eL[:,None]+eR[None,:]
    x=(aL[:,None]*aR[None,:])/E
    T=np.zeros((len(readL),len(readR)))
    for ii,i in enumerate(readL):
        Pi=np.outer(UL[i,:],UL[i,:])      # projector on left site i in eigenbasis
        y=Pi@x                            # (Pi (x) I) x
        z=y/E                             # R2
        for jj,j in enumerate(readR):
            Pj=np.outer(UR[j,:],UR[j,:])
            T[ii,jj]=-2*np.sum(x*(z@Pj.T))  # x^T (I(x)Pj) R2 (Pi(x)I) x  (symmetric)
    return T
def sig(M):
    w=np.linalg.eigvalsh(M); return int((w>1e-12*abs(w).max()).sum()-(w<-1e-12*abs(w).max()).sum())
res={}
for n in range(2,13):
    hist={}
    for s in range(200):
        ps=rng.choice([0.1,1,5,20]); hs=rng.choice([0.1,0.5,1,3])
        hL=rail(n,ps,hs); hR=rail(n,rng.choice([0.1,1,5,20]),rng.choice([0.1,0.5,1,3]))
        off=rng.integers(0,2)
        readL=list(range(1-off,n+1-off))   # distances from source
        readR=list(range(1,n+1))
        # reflected geometry: left cell index increases toward the wall from the far end -> reverse left order
        T=Tmat(hL,hR,readL[::-1],readR)
        k=sig(T+T.T); hist[k]=hist.get(k,0)+1
    # aligned control (Pi=I): same orders
    T=Tmat(hL,hL,list(range(1,n+1)),list(range(1,n+1)))
    res[n]=(hist,sig(T+T.T))
    print(n,"reflected sig hist",hist,"aligned-same-carrier control sig",res[n][1],flush=True)
