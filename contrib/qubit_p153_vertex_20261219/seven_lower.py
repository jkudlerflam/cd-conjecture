"""A covering by exact Lagrangian bounds for simultaneous transport and vertices."""
from pathlib import Path
import json
from flint import arb, arb_mat, ctx
from seven import vertices, symmetric, rows, project, norm


def column(items):
    return arb_mat([[x] for x in items])


def dot(x,y):
    return (x.transpose()*y)[0,0]


def definite(A):
    z = A.tolist()
    for k in range(1,len(z)+1):
        assert arb_mat([r[:k] for r in z[:k]]).det() > 0


def gram(key):
    L,h,f = vertices(key)
    B = L.transpose()
    return rows(key), B*L, B*h, B*f, norm(h)**2, norm(f)**2


def dual(data, t, w, extra=None):
    """Eliminate all corrected derivative entries from a quadratic lower bound."""
    Z,L,h,f,hh,ff = data
    assert len(w) == 7 and min(w)>0
    G, D = symmetric(t.entries()[:10]), symmetric(t.entries()[10:])
    F, c = project(Z, D*G.inv(), w[:5])
    R = [(x-z)*u for x,z,u in zip(F,Z,c)]
    P, S = R[1]*G.inv(), R[4]*G.inv()
    Q = (R[3]+S*D)*G.inv()
    if extra is not None:
        P,Q,S = extra(Z,c,P,Q,S)
    a,b = w[5]/hh, w[6]/ff
    H = arb_mat(20,20)
    for i in range(10):
        for j in range(10):
            H[i,j] = L[i,j]*a
            H[i+10,j+10] = L[i,j]*b
    y = column((h*a).entries()+(f*b).entries())
    E = [symmetric([int(i==j) for j in range(10)]) for i in range(10)]
    zero = 0*P
    for z,u,l,m in zip(Z,c,[zero,-P,zero,-Q,-S],[P,zero,Q,S,zero]):
        C = arb_mat([(B*e).entries() for B in (l,m) for e in E])
        H -= C*C.transpose()/u
        y -= C*column(z.entries())
    return H,y,w[5]+w[6]


def sliced(H,y,d,ell,center):
    """Minimize on ell^t (form-center) = s. Coefficients in ascending order."""
    n = H.nrows()
    k = max(range(n),key=lambda i:abs(float(ell[i,0])))
    I = arb_mat([[int(i==j) for j in range(n)] for i in range(n)])
    u = column([int(i==k) for i in range(n)])/ell[k,0]
    Q = arb_mat([row for j,row in enumerate((I-ell*u.transpose()).tolist()) if j!=k])
    A = Q*H*Q.transpose()
    definite(A)
    R = Q.transpose()*A.inv()*Q
    v = H*center-y
    w = H*u
    return (d+dot(center,v-y)-dot(v,R*v),
            2*(dot(u,v)-dot(w,R*v)), dot(u,w)-dot(w,R*w))


def check():
    raw = json.loads(Path("seven_lower.json").read_text())
    ell = column(raw["coefficients"])
    cases = raw["proposals"]
    center = column(cases["1.0"]["center"])
    data = gram("even128")
    threshold = arb(3289093)/10**8
    points = [-28000,-4000,-400,-35,35,400,4000,28000]
    rules = [(1.25,-120),(1.,-100),(1.,-10),(1.,0),(1.,10),(1.,100),(1.,300)]
    assert len(rules) == len(points)-1
    for (scale,shift),l,r in zip([(1.8,0)]+rules,[points[0]]+points, [points[-1]]+points[1:]):
        sol = cases[str(scale)]
        t = column(sol["center"])+ell*(arb(shift)/10**6/dot(ell,ell))
        weights = list(map(arb,sol["weights"]))
        H,y,d = dual(data,t,weights)
        a,b,c = sliced(H,y,d-threshold**2*sum(weights),ell,center)
        low, high = arb(l)/10**6, arb(r)/10**6
        if scale == 1.8:
            assert c>0 and b+2*c*low<0 and b+2*c*high>0
            name = "outside"
        else:
            assert c<0
            name = "inside"
        margins = [a+b*s+c*s*s for s in (low,high)]
        assert min(margins)>0
        print(name,l,r,"/1e6",*(z.str(7) for z in margins))


if __name__ == "__main__":
    ctx.prec = 192
    check()
