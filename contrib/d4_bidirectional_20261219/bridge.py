"""Polynomial-size transfer from simultaneous extension and deletion."""
from pathlib import Path
import sys

sys.path.append(str(Path(__file__).resolve().parents[1]/"d4_crossings_20261219"))
import cross as C
from flint import arb, arb_mat, ctx


def dot(u,v):
    return (u.transpose()*v)[0,0]


def transfer(n, h, mass, field=0, roots=C.intervals, *, reflection=None, fee=0, mix=None, pin_gap=0):
    """Use integer h, mass, field. h is in forward, output-first order."""
    assert h[0]*h[3] != h[1]*h[2]
    # With a positive pin gap return only the ordinary interference
    # through the excited wall. This variant assumes zero field.
    if pin_gap:
        assert pin_gap > 0 and field == 0 and mix is not None

    def ends(k):
        return [C.path(k,h,mass,field,True,fee=fee),C.path(k,h,mass,field,fee=fee)]
    minus, central, plus = [ends(k) for k in (n-1,n,n+1)]
    D = central[0][0][0]
    E = roots(D)[0]
    dE = D.derivative()(E)
    Q = minus[0][0][0]
    dQ = Q.derivative()
    ys = roots(Q)
    assert ys[0] > E+abs(field) and ys[0]+roots(plus[0][0][0])[0] > 2*E

    def direction(row):
        _,A,V = row
        return [p(E)/A(E) for p in V]

    W,T = C.frame(n,h,E,central[0],direction(central[0][0]))
    if reflection is not None:
        assert h[1] == h[2] and field == 0
        TW = T.transpose()*arb_mat([W.tolist()[0]]+W.tolist()[:0:-1])
        reflection.append(arb_mat([[TW[i,j] for j in range(1,n+1)] for i in range(1,n+1)]))
    data = []
    for j, frame in enumerate((W,T)):
        k = -j
        row = central[j][k]
        v = direction(row)
        assert 1+v[0] > 0
        assert all((frame[i,0]-v[i]).contains(0) for i in range(n+1))
        local = C.turn(C.eye(n+1),arb(1),v)
        O = frame.transpose()*local
        O = arb_mat([[O[i,r] for r in range(1,n+1)] for i in range(1,n+1)])
        u = C.col([x/(1+v[0]) for x in v[1:]])
        rho = (row[1](E)+row[2][0](E))/dE
        a,b,c,d = h
        if not j:
            b,c=c,b
        x = C.col([int(i == (n-1 if j else 0)) for i in range(n)])

        def contact(rows, z, deleting):
            # Principal old block, with the end being extended left uncharged.
            den,A,V = rows[1 if not j else -2]
            assert abs(den(z)) > 0
            f = -arb(fee)/den(z)
            l = 1+f*(A(z)+V[0](z))
            w = [f*t(z) for t in V[1:]]
            if deleting:
                w.insert(n-1 if j else 0,arb(0))
            return l,C.col(w)

        if fee:
            ld,wd = contact(central[j],E,True)
        exp, delete = [], []
        for y in ys:
            # Extension on the additional site, including any pin cost.
            z = 2*E-y-pin_gap
            den,A,V = plus[j][k]
            p = (A(z)+V[0](z))/den(z)
            r = [v0(z)/den(z) for v0 in V[1:]]
            l = r.pop(k)
            r = C.col(r)
            vec = r*(-c-d*dot(u,u))+u*((a+b)*p+(c+d)*l+2*d*dot(u,r))
            if fee:
                le,we = contact(plus[j],z,False)
                vec += (u*(a*p+c*l)-r*c)*(le-1)+we*(b*p+d*l)+u*(d*dot(we,r))
            exp.append(O*vec*rho)
            # Deletion residue at y without the energy denominator.
            _,A,V = minus[j][k]
            p,q = (A(y)+V[0](y))/dQ(y),(A(y)-V[0](y))/dQ(y)
            r = [v0(y)/dQ(y) for v0 in V[1:]]
            r.insert(n-1 if j else 0,arb(0))
            r = C.col(r)
            vec = (x*(a*p+b*q-(c-d)*dot(u,r))
                   +r*(a-b+(c-d)*dot(u,x))+u*(c*p+d*q))
            if fee:
                t = x*p+r
                w = x*b+u*d
                vec += (t*(a+c*dot(u,x))+u*(c*p)-x*(c*dot(u,t)))*(ld-1)
                vec += w*dot(wd,t)+t*dot(w,wd)-wd*dot(w,t)
            if mix is not None:
                if fee:
                    q = q+2*dot(wd,r)+p*dot(wd,wd)
                    r = (r+wd*p)*ld
                    p = ld*ld*p
                y0 = x*(b*b*q-a*a*p)+r*(2*a*b)
                y1 = x*(d*d*q-c*c*p)-r*(2*c*d)
                link = y0-y1*dot(u,u)+u*(2*(dot(u,y1)-a*c*p+b*d*q))
                link += (r*dot(u,x)-x*dot(u,r))*(2*(a*d+b*c))
                link *= arb(mix[j])/(E+(field if j else -field)-y)
                vec = link if pin_gap else vec+link
            delete.append(O*vec*(rho/2))
        def columns(B):
            return arb_mat([[c[i,0] for c in B] for i in range(n)])
        data.append((columns(exp),columns(delete)))
    (LE,LD),(RE,RD)=data
    for i,y in enumerate(ys):
        denom = (y-E)*(y-E+pin_gap)-field*field
        for j in range(n):
            RD[j,i] = RD[j,i]/denom
            LD[j,i] = LD[j,i]/denom
    return RD*LE.transpose()-RE*LD.transpose(),E
if __name__ == "__main__":
    ctx.prec = 1536
    h = (0,2,4,2)
    mass = -4
    B,E = transfer(2,h,mass)
    tail = C.spacing(2,h,mass,3,C.fmpq(14,25),E)
    signs = C.signs(B,[0,4])
    assert signs[0] < 0 < signs[1]
    print("two bits", "tail", tail, "grid 0,4", *[x.str(8) for x in signs])
    for n in range(2,25,2):
        B,E = transfer(n,h,mass)
        det = B.det()
        assert abs(det) > 0
        print(n,"fixed-path determinant",det.str(8))
