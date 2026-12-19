"""Exact checks for the reduced path multiplicity rule, including both signs."""
from itertools import product
from flint import fmpq
from cross import path, spacing


def predict(n,h,m,F):
    u,v,w,r=h
    if not m:
        if u*w+v*r==0 and u*u+v*v==w*w+r*r:
            return None                 # every root has multiplicity two
        return [0] if F==0 and n%2==0 else []
    if F or not all(h) or not u*w+v*r:
        return []
    a=fmpq(2*m*u*w,u*w+v*r)
    b=a-2*m
    t=(u*u/a+v*v/b)/a
    if w*w/a+r*r/b!=t*b:
        return []
    p,q=1,1
    for i in range(n):
        p,q=q,q-t*p
    return [m-a] if not q else []


def check(n,h,m,F,expected=None):
    D=path(n,h,m,F)[-1][0]
    C=D.gcd(D.derivative())
    assert C.gcd(C.derivative()).degree()==0
    if expected is None:
        expected=predict(n,h,m,F)
    if expected is None:
        assert C*C==D
        return -1
    assert len(expected)==C.degree() and all(C(x)==0 for x in expected)
    return len(expected)


def run():
    counts={-1:0,0:0,1:0}
    for h in product((-4,-2,0,2,4),repeat=4):
        u,v,w,r=h
        if not u*r-v*w or u*v==w*r==0:
            continue
        for n,m,F in product((3,4,5,6),(0,2,-3),(0,1)):
            counts[check(n,h,m,F)]+=1
    print(sum(counts.values()),"exact multiplicity comparisons",counts)
    # Scale every energy in these examples by two for the integer recurrence.
    for n,h,m,F,z in [(2,(36,144,-80,180),-160,35,-270),
                      (4,(6,16,-16,24),-15,0,-25),
                      (4,(2,3,-3,-6),2,0,1),
                      (4,(3,2,-2,4),-1,0,-7)]:
        H=tuple(2*a for a in h)
        assert check(n,H,2*m,2*F,[2*z])==1
        if n>2:
            assert predict(n,H,2*m,2*F)==[2*z]
        print("n",n,"h",h,"m",m,"F",F,"double root",z)
    # At the last point E=-7 is the ground energy by the positive congruence.
    tail=spacing(4,H,-2,fmpq(209,25),fmpq(7,10),-14)
    print("four-bit double-ground spacing verified, tail from",tail)


if __name__=="__main__":
    run()
