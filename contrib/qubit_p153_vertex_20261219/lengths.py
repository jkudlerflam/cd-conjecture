"""A rectangular cover for one symmetric pair on all three four-term states."""
import json
from pathlib import Path
from itertools import product, combinations

from flint import arb, arb_mat, ctx
from seven_lower import gram, dual, column, dot, definite, sliced
from parities import witness, multipliers


def coordinates(E):
    n = E.ncols()
    i,j = max(combinations(range(n),2),
              key=lambda p:abs(float(E[0,p[0]]*E[1,p[1]]-E[0,p[1]]*E[1,p[0]])))
    I = arb_mat([[int(k==l) for k in range(n)] for l in range(n)])
    Z = arb_mat([I.tolist()[k] for k in (i,j)]).transpose()
    K = Z*(E*Z).inv()
    Q = arb_mat([row for k,row in enumerate((I-K*E).transpose().tolist()) if k not in (i,j)])
    return K,Q


def prior(data,weights,center,E,eps):
    A = arb_mat(20,20)
    b = arb_mat(20,1)
    d = arb(0)
    for (_,M,h,f,hh,ff),w in zip(data,weights):
        for pos,rhs,den,u in [(0,h,hh,w[5]),(10,f,ff,w[6])]:
            d += u*(1-eps**2)
            for i in range(10):
                b[pos+i,0] += rhs[i,0]*u/den
                for j in range(10):
                    A[pos+i,pos+j] += M[i,j]*u/den
    definite(A)
    opt = A.solve(b)
    slack = dot(b,opt)-d
    assert slack > 0
    for row in E.tolist():
        v = column(row)
        limit = abs(dot(v,opt-center))+(slack*dot(v,A.solve(v))).sqrt()
        print("coordinate bound",limit.str(9))
        assert limit < arb(1)/50


def expected():
    for sign in (-1,1):
        for l,h in [(170,700),(700,4000),(4000,20000)]:
            yield [[sign*l,sign*h]]
        for l,h,a,b in [(-170,170,120,20000),(22,170,-120,120),
                        (-22,22,18,120),(9,22,-18,18)]:
            yield [[sign*l,sign*h],[sign*a,sign*b]]
    yield [[-9,9],[-18,18]]


def check():
    raw = json.loads(Path("lengths.json").read_text())
    data = [gram(k) for k in ("even128","even256","odd256")]
    center, E = column(raw["center"]),arb_mat(raw["probes"])
    weights = [list(map(arb,w)) for w in raw["sums"]]
    assert len(data)==len(weights)
    eps = arb(4388233)/10**8
    witness(data,column(raw["point"]),[list(map(arb,w)) for w in raw["weights"]],
            eps+arb(1)/10**8, (64,65,313,314))
    prior(data,weights,center,E,eps)
    K,Q = coordinates(E)
    for test,axes in zip(raw["tests"],expected(),strict=True):
        assert test["axes"] == axes
        extra = multipliers(test["W"],1,arb(test["scale"]))
        M,h,d = dual(data[0],center,weights[0],extra)
        for g,w in zip(data[1:],weights[1:]):
            m,r,t = dual(g,center,w,extra)
            M += m
            h += r
            d += t
        d -= eps**2*sum(map(sum,weights))
        grid = [[arb(j)/10**6 for j in pair] for pair in axes]
        if len(axes) == 1:
            a,b,c = sliced(M,h,d,column(E.tolist()[0]),center)
            assert c < 0
            margins = [a+b*s+c*s*s for s in grid[0]]
        else:
            F = Q*M*Q.transpose()
            definite(F)
            R = Q.transpose()*F.inv()*Q
            v = M*center-h
            a = d+dot(center,v-h)-dot(v,R*v)
            b = K.transpose()*(v-M*R*v)*2
            C = K.transpose()*(M-M*R*M)*K
            assert C[0,0]<0 and C[1,1]<0
            corners = [column(p) for p in product(*grid)]
            margins = [a+dot(b,x)+dot(x,C*x) for x in corners]
        assert all(x>0 for x in margins)
        print(axes,"/1e6, least corner margin",min(x.lower() for x in margins).str(7))


if __name__ == "__main__":
    ctx.prec = 192
    check()
