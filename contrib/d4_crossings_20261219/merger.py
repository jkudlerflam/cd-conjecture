"""Expansion at the two-label quadratic touching, with the physical joint factor."""
from flint import arb,acb_mat
from second import run
from speeds import DJOINT


def constants():
    w,q0,q2,q4,d3,B,D=run()
    scale=8*DJOINT
    a=-scale*q2(w)/d3(w)
    b=-scale*q4.derivative()(w)/d3(w)
    t=(-q0(w)/q2(w)).sqrt()
    G=B+D*w
    M=acb_mat((G+G.transpose())*t/2)+acb_mat((G-G.transpose())/2)*1j
    assert M.det().contains(0)
    d=-M.charpoly()[1]
    assert d.imag.contains(0)
    v=scale*(1+t*t).sqrt()*abs(2*t*q2(w)/d.real)
    linear=arb.pi()/(6*v)
    soft=(1-1/arb(2).sqrt())*arb(1.5).zeta()/(2*(arb.pi()*a).sqrt())
    for name,x in (("quadratic curvature coefficient",a),
                   ("detuning in squared amplitude",b),
                   ("linear speed",v),("linear constant",linear),
                   ("soft constant",soft)):
        assert x>0 and x.rel_accuracy_bits()>65
        print(name,x.str(15))


if __name__=="__main__":
    constants()
