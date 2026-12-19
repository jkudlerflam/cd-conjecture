"""An exact seven-product trimer witness at u=1."""
import sympy as sp

I = sp.I
t = (-1+I*sp.sqrt(15))/4
a, b = sp.Rational(99,100), sp.Rational(19,20)
waves = [(a,b/t,-6+7*I), (a,b*t,-9), (b,a*t,-9),
         (b*t*t,a*t,-6-7*I), (b,b/t,5-6*I),
         (b,b*t,16), (b*t*t,b*t,5+6*I)]


def real(x):
    return sp.expand(sp.re(sp.expand_complex(x)))


def evaluate():
    norm, hop, other = 0, 0, 0
    for z,w,c in waves:
        for Z,W,C in waves:
            iz, iw = z.conjugate(), w.conjugate()
            r,s = sp.expand_complex(iz*Z).expand(), sp.expand_complex(iw*W).expand()
            g = sp.expand_complex(c.conjugate()*C/((1-r)*(1-s))).expand()
            norm += real(g)
            h = [t*iz, Z*iw, W]
            hop += real(2*g*sum(h))
            other += real(g*(2*sum(v*v for v in h)
                             -sum((1-j)*(2+2*j/3) for j in (r,s))))
    print("number of products", len(waves))
    print("norm squared", norm.evalf(14))
    assert norm>0
    e = sp.radsimp((hop+other)/norm)
    print("trial energy", e.evalf(18))
    assert e < -sp.Rational(6769646,1000000)
    assert -sp.Rational(451952654,10**8)-sp.Rational(9,4)-e>sp.Rational(12,10**5)
    print("certified binding > 0.00012 below pair plus atom")


if __name__ == "__main__":
    evaluate()
