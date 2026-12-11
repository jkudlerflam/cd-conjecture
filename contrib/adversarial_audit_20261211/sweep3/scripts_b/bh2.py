import numpy as np
# exact 2-boson problem K=0 for truncated BH (n<=3 irrelevant for 2 bosons): relative coord r=0..L/2
def E2(U,V,L,t=1.0):
    # basis: r=0 (doublon), r=1..L//2 ; K=0 symmetric states
    # use explicit construction on two-particle configs with translation sym
    N=L//2+1; H=np.zeros((N,N))
    # states |r> = (1/sqrt(Norm)) sum_j |j, j+r>
    # hopping: particle moves; K=0 -> relative coordinate hopping amplitude -t* (2 directions combine)
    H[0,0]=U
    for r in range(1,N): H[r,r]=V if r==1 else 0
    # doublon -> r=1: amplitude -t*sqrt2 per move, two moves (left/right), state norms: |0> has L configs, |r>(0<r<L/2) has L configs, r=L/2 has L/2 configs
    H[0,1]=H[1,0]=-t*np.sqrt(2)*np.sqrt(2)
    for r in range(1,N-1):
        a=-2*t
        if r+1==L//2: a=-2*t/np.sqrt(2)*1  # norm correction
        H[r,r+1]=H[r+1,r]=a
    if True:
        # fix last link properly: |L/2> = sum_{j<L/2}|j,j+L/2>, norm sqrt(L/2); |r>, norm sqrt(L)
        r=N-2; H[r,r+1]=H[r+1,r]=-2*t*np.sqrt(L/2)/np.sqrt(L)*np.sqrt(2)
    return np.linalg.eigvalsh(H)[0]
for L in [16,32,64,128,256,512,2048]:
    print(L, 'E2-2E1 =', round(E2(2.0,-0.8,L)-2*(-2.0),6))
