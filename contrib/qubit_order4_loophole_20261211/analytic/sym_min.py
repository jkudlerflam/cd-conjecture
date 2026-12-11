"""[proved, symbolic] The two leading-order least-squares problems of ANALYTIC.md section 1.3.
Gap 3: the fully occupied string T={0,1,2,3} gets three bond constraints psi(T)=c_b with
       c_(0,1)=c_(2,3)=al*be, c_(1,2)=al^2+be^2-p ;  min_psi sum|psi-c_b|^2 = (2/3)|p-(al^2-al*be+be^2)|^2.
Gap 4: the shared relief amplitude y=psi({0,2,4})/eps enters the two triples {0,1,2,4} and {0,2,3,4}:
       residual pairs (psi1 + al*y, psi1 + be*y - al^2 + p) and (psi2 - be^2 + al*y + p, psi2 + be*y);
       min over psi1, psi2, y = |p-(al^2+be^2)/2|^2.
Also: identity X3 - X4 = -(al-be)^2/2, |X3-X4| = Pi2 = |al-be|^2/2.
Real/imag parts are treated separately so the minimisation is an honest real least-squares problem."""
import sympy as sp
ar, ai, br, bi, pr, pi_ = sp.symbols('ar ai br bi pr pi', real=True)
al = ar + sp.I*ai; be = br + sp.I*bi; p = pr + sp.I*pi_
def absq(z): return sp.expand(sp.re(z)**2 + sp.im(z)**2)
def cmin(expr_list, vars_c):
    xs = []
    subs = {}
    for v in vars_c:
        x, y = sp.symbols(v + '_r ' + v + '_i', real=True); xs += [x, y]; subs[v] = x + sp.I*y
    F = sum(absq(e(subs)) for e in expr_list)
    sol = sp.solve([sp.diff(F, x) for x in xs], xs, dict=True)[0]
    return sp.simplify(F.subs(sol))
# gap 3
c1 = al*be; c2 = al**2 + be**2 - p
E3 = cmin([lambda s: s['psi'] - c1, lambda s: s['psi'] - c2, lambda s: s['psi'] - c1], ['psi'])
X3 = p - (al**2 - al*be + be**2)
print('gap3 residual - (2/3)|X3|^2 =', sp.simplify(sp.expand(E3 - sp.Rational(2, 3)*absq(X3))))
# gap 4
E4 = cmin([lambda s: s['psi1'] + al*s['y'], lambda s: s['psi1'] + be*s['y'] - al**2 + p,
           lambda s: s['psi2'] - be**2 + al*s['y'] + p, lambda s: s['psi2'] + be*s['y']], ['psi1', 'psi2', 'y'])
X4 = p - (al**2 + be**2)/2
print('gap4 residual - |X4|^2 =', sp.simplify(sp.expand(E4 - absq(X4))))
# isolated particle: triple {0,1,2} with relief y=psi({0,2})/eps has zero residual
E1 = cmin([lambda s: s['psi'] + al*s['y'], lambda s: s['psi'] + be*s['y'] - al**2 + p], ['psi', 'y'])
print('isolated triple residual =', sp.simplify(E1), '(needs al != be)')
# gap 2 order-2 penalty: triple {0,1,2} from {0,2} with constraints psi + eps*al, psi + eps*be
E2 = cmin([lambda s: s['psi'] + al, lambda s: s['psi'] + be], ['psi'])
print('gap2 residual - |al-be|^2/2 =', sp.simplify(sp.expand(E2 - absq(al - be)/2)))
print('X3 - X4 + (al-be)^2/2 =', sp.simplify(sp.expand(X3 - X4 + (al - be)**2/2)))
