# adaptation of d8_uniform_walls check_budget.py to m=n+2=4, D=64 (n=2); u,chi of COEFFICIENT member (tiny) and |u|,|chi|<=1 variants
from fractions import Fraction as Q
from math import log2
def ok(m,D,tp,uchi_term):
    b=m+1
    su=(2+Q(4**m,D))/D**(2*m); sl=Q(2,3*(2*D+12)**(2*(m-1)))
    t=Q(1,2**tp); lam=t**5; alpha2=lam*t**30
    # alpha = sqrt(alpha2): use float-safe upper rational
    import math
    alpha=Q(math.sqrt(float(alpha2))*1.0000001) if float(alpha2)>0 else Q(0)
    tau=lam**2*t**2; phi=2*m*tau; r0=10**6*(D+23)*alpha
    v=40*lam+phi+r0
    if v>=Q(1,2): return False
    sigma=v/(Q(1,2)-v); pin=(2*phi+12*lam*sigma+128*lam*sigma**2+2*r0)/lam
    conv=t**2/(8*(1-t**2/4))
    eta1=lam*(4*sigma**2+32*v*sigma+8*r0)+2*lam**2*(conv+2*sigma**2+2*pin)
    eta=eta1+40*(r0+64*lam*sigma**2)
    budget=5*eta/lam**2+(2*b*t**2 if uchi_term else 0)
    return budget<su/2, float(su), bool(2*sl>5*b*su)
for uc in (True,False):
    for tp in range(10,80):
        r=ok(4,64,tp,uc)
        if r and r[0]:
            print("uchi_term",uc,"first passing t=2^-%d=%.2e"%(tp,2.0**-tp),"scalar_upper",r[1],"scalar test",r[2]); break
