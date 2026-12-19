"""Exact exterior tuning at a tied four-bit walk, checked in two frames."""
from flint import ctx, arb, acb_mat, fmpq
import cross as C
from tilt import exterior
from direct import direct
from fixed_eight import explicit
from speeds import interpolate, DJOINT


def pf(B):
    A = B-B.transpose()
    return A[0, 1]*A[2, 3]-A[0, 2]*A[1, 3]+A[0, 3]*A[1, 2]


def tune(B, X):
    # Rank-one X makes the Pfaffian affine.
    p, h = pf(B), pf(B+X)-pf(B)
    assert p > 0 or p < 0
    tau = -p/h
    assert tau < 0
    T = B+tau*X
    assert pf(T).contains(0)
    A, S = (T-T.transpose())/2, (T+T.transpose())/2
    rows = [(acb_mat(S*j)+acb_mat(A)*1j).charpoly() for j in range(5)]
    q, t, v = [interpolate([p[k].real for p in rows]) for k in range(3)]
    assert q[0].contains(0) and t[0].contains(0) and v[0] < 0
    assert q[2]*q[4] < 0
    s = (-q[2]/q[4]).sqrt()
    # Coefficient of degree two in det(iA+x S-y I).
    delta = t[1]**2-4*q[2]*v[0]
    assert delta > 0
    c = [(-t[1]+sign*delta.sqrt())/(2*v[0]) for sign in (-1, 1)]
    assert c[0]*c[1] < 0
    root = s.atan()/arb.pi()
    w = (1+s*s).sqrt()*abs(q.derivative()(s)/t(s))
    assert 0 < root < .5 and w > 0
    return [tau, q[2], q[4], root]+[8*DJOINT*x for x in c+[w]]


def run():
    ctx.prec = 768
    h, m = (-5, 2, 2, -5), -2
    B, E = C.transfer(4, h, m)
    tail = C.spacing(4, h, m, 8, fmpq(7, 15), E)
    L, R = exterior(4, h, m, 0, E)
    A = direct(4, h, m)
    l, r = explicit(4, h, m)
    assert A.overlaps(B) and l.overlaps(L) and r.overlaps(R)
    print('energy', E.str(18), 'competitor tail', tail)
    y = tune(B, L*R.transpose())
    z = tune(A, l*r.transpose())
    for k, x, w in zip(('tau', 'q2', 'q4', 'k/pi', 'slope +', 'slope -',
                         'outer speed'), y, z):
        assert x.overlaps(w) and min(x.rel_accuracy_bits(), w.rel_accuracy_bits()) > 140
        print(k, x.str(17))
    d = 28*arb(2).sqrt()/141
    print('source phase slope', (-2*DJOINT*y[0]/d).str(16))


if __name__ == '__main__':
    run()
