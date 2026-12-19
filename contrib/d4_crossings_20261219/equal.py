"""An intermediate-value certificate for equal physical-band velocities at n=4."""
from flint import arb,arb_mat,acb_mat,ctx,fmpq
from cross import transfer,intervals,path,signs,spacing
from speeds import calc

PREFIX="4706061189789625261914893533024043271"
L=10**(len(PREFIX)-1)


def get(x):
    # The walk and the price have been multiplied by 2L.
    h=(-30*L,-2*x,12*L,-40*L)
    m=-8*L
    B,z=transfer(4,h,m)
    D,A,V=path(4,h,m,0,True)[0]
    E=intervals(D)
    w=(A(z)+V[0](z))/D.derivative()(z)
    assert w>arb(1)/32 and E[1]-z>2*L
    # A whole spacing margin of 1/100 in unscaled energy.
    assert z+(18+fmpq(9,5)*8+fmpq(1,100))*(2*L)<0
    spacing(4,h,m,(18-fmpq(1,100))*(2*L),fmpq(9,5)*(2*L),z)
    B=B*(2*L)
    S=(B+B.transpose())/2
    K=(B-B.transpose())/2
    def coeff(t):
        p=(acb_mat(S*t)+acb_mat(K)*1j).charpoly()
        return p[0].real,-p[1].real
    q0=coeff(0)[0]
    q4=S.det()
    q,d=coeff(1)
    q2=q-q0-q4
    d3=(coeff(2)[1]-2*d)/6
    d1=d-d3
    signal=d1*d1*q4-2*d1*d3*q4-(q0-q2)*d3*d3
    print("x",str(x)[0]+"."+str(x)[1:],"signal",signal.str(10))
    return B,w,signal


def check():
    ctx.prec=1024
    B,w,a=get(int(PREFIX))
    _,_,b=get(int(PREFIX)+1)
    assert a*b<0
    # The uniform error is for w^2 B, by the two-path inverse estimate.
    M=B*(w*w)+arb_mat([[arb(0,arb(128)/L) for _ in range(4)] for _ in range(4)])
    p=signs(M,[0,1,100])
    assert p[0]>0 and p[1]<0 and p[2]>0
    print("bracketed signs"," ".join(v.str(7) for v in p))
    print("approximate scales at lower endpoint")
    calc(B,[0,1,100])


if __name__=="__main__":
    check()
