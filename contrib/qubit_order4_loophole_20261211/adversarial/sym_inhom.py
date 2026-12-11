"""Symbolic: bond-resolved identity. If X3(x)=X3(x+1)=0 then the gap-4 penalty at x equals
w1 w2/(w1+w2) |a_{x+1}-b_{x+2}|^2, i.e. it is proportional to the gap-2 amplitude at x+1."""
import sympy as sp
a0,a1,a2,a3,b0,b1,b2,b3,b4,p1,p2 = sp.symbols('a0 a1 a2 a3 b0 b1 b2 b3 b4 p1 p2')
X3_0 = p1 - a0*a1 - b1*b2 + a0*b2
X3_1 = p2 - a1*a2 - b2*b3 + a1*b3
y  = (p1 - a0*a1)/(a0-b1)
yp = -(p2 - b2*b3)/(a2-b3)
sol = {p1: sp.solve(X3_0, p1)[0], p2: sp.solve(X3_1, p2)[0]}
print('y  at X3(x)=0   :', sp.simplify(y.subs(sol)))
print("y' at X3(x+1)=0 :", sp.simplify(yp.subs(sol)))
print("y - y' =", sp.factor(sp.simplify((y-yp).subs(sol))))
# period-2 specialisation: X3(e)=X3(o)=0 => X4 amplitude
ae,ao,be,bo,pe,po = sp.symbols('ae ao be bo pe po')
X3e = po - ae*ao - bo*be + ae*be
X3o = pe - ao*ae - be*bo + ao*bo
X4 = (pe+po)/2 - (ae*ao+be*bo)/2
s = sp.solve([X3e, X3o], [pe, po])
print('period 2, X3e=X3o=0 => X4 =', sp.factor(X4.subs(s)))
s2 = sp.solve([X3e, X4], [pe, po])
print('period 2, X3e=X4=0 => X3o =', sp.factor(X3o.subs(s2)), ' with', s2)
print('  at ae=ao=1, be=bo=-1:', {k: v.subs({ae:1,ao:1,be:-1,bo:-1}) for k, v in s2.items()},
      'X3o =', X3o.subs(s2).subs({ae:1,ao:1,be:-1,bo:-1}))
# general bond-dependent: X3(x)=0 and X4(x)=0 (y=y') force p_{x+2}=a2*b2 and then X3(x+1) = -(a1-b2)(a2-b3)
y0 = sp.simplify(y.subs({p1: sp.solve(X3_0, p1)[0]}))
p2sol = sp.solve(sp.Eq(yp, y0), p2)[0]
print('X3(x)=X4(x)=0  =>  p_{x+2} =', sp.factor(p2sol), ';  X3(x+1) =', sp.factor(X3_1.subs(p2, p2sol)))
