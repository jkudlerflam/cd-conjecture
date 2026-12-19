"""Exact sign and transversality bounds for the two allowed wall channels."""
from cross import arb,arb_mat,acb_mat,ctx,fmpq,transfer
from direct import direct
from speeds import interpolate


def run():
    ctx.prec=800
    h=(33,32,-23,48)
    m=-13
    u=[]
    for j in range(5):
        B,z=transfer(4,h,m,wall_gap=1,wall_weight=j)
        C=direct(4,h,m,wall_gap=1,wall_weight=j)
        assert B.overlaps(C)
        u.append(B)
    rows=[]
    for B in u:
        S=(B+B.transpose())/2
        K=(B-B.transpose())/2
        q0=K.det()
        q4=S.det()
        q2=(acb_mat(S)+acb_mat(K)*1j).det().real-q0-q4
        d3=-S.charpoly()[1]
        rows.append([q0,q2,q4,d3])
    q0,q2,q4,d3=map(interpolate,zip(*rows))
    whole=arb(0).union(arb(1)/100)
    assert q0(whole)>0 and q2(whole)<0 and not d3(whole).contains(0)
    assert q4.derivative()(whole)<0
    assert q4(0)>0 and q4(whole)*4*q0(whole)<q2(whole)**2
    for name,p in zip(("q0","q2","q4'","d3"),(q0,q2,q4.derivative(),d3)):
        print("w in [0,0.01]",name,p(whole).lower().str(9),p(whole).upper().str(9))
    l,r=arb(0),arb(1)/100
    assert q4(r)<0
    for _ in range(130):
        mid=(l+r)/2
        if q4(mid)>0:
            l=mid
        else:
            assert q4(mid)<0
            r=mid
    root=l.union(r)
    print("w critical",root.str(25),"r critical",root.sqrt().str(25))
    return root,q0,q2,q4,d3,u[0],u[1]-u[0]


if __name__=="__main__":
    run()
