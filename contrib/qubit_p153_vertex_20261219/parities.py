"""Simultaneous seven-array fit to the even and odd 256-site states."""
import json
from pathlib import Path
from flint import arb, arb_mat, ctx
from seven import symmetric, project, norm, positive, PAIRS
from seven_lower import gram, dual, sliced, column, dot


def witness(data, center, weights, upper, endpoints=(60,61,305,306)):
    G,D = symmetric(center.entries()[:10]),symmetric(center.entries()[10:])
    assert positive(G)
    for s in (-1,1):
        for i,x in enumerate(endpoints):
            assert (D-G*(arb(x*s)/1000)).det()*(1,-1,-1,1)[i] > 0
    assert len(data) == len(weights)
    for (Z,L,h,f,hh,ff),w in zip(data,weights):
        assert len(w) >= 5 and min(w) > 0
        F,_ = project(Z,D*G.inv(),w[:5])
        err = [norm(x-z)/norm(z) for x,z in zip(F,Z)]
        for t,u,v in ((center.entries()[:10],h,hh),(center.entries()[10:],f,ff)):
            a = column(t)
            err.append((1+dot(a,L*a-2*u)/v).sqrt())
        assert len(err) == 7 and max(err) < upper
        print("witness",*(x.str(10) for x in err))


def triple(zero, G, D):
    return [(D,zero,zero),(-G,zero,zero),(zero,D,zero),
            (zero,-G,D),(zero,zero,-G)]


def multipliers(proposals, sign, scale=None):
    """Make three more test matrices, with no optimality assumption."""
    def compute(Z,c,P,Q,S):
        gram = arb_mat(12,12)
        rhs = arb_mat(Z[0].nrows(),12)
        signs = [sign if (i<2)!=(j<2) else 1 for i,j in PAIRS]
        signs += [sign if (i<2)==(j<2) else 1 for i,j in PAIRS]
        for idx,row in enumerate(proposals):
            t = [arb(x)*s for x,s in zip(row,signs)]
            G,D = symmetric(t[:10]),symmetric(t[10:])
            for z,u,blocks in zip(Z,c,triple(0*G,G,D)):
                M = arb_mat([a+b+d for a,b,d in zip(*(B.tolist() for B in blocks))])
                gram += M.transpose()*M/u
                if idx == 0:
                    rhs += z*M
        coeff = (rhs*gram.inv()).tolist()
        out = []
        for i,Y in enumerate((P,Q,S)):
            K = arb_mat([row[4*i:4*i+4] for row in coeff])
            out.append((21*K+4*Y)/arb(25) if scale is None else K*scale)
        return out
    return compute


def check():
    raw = json.loads(Path("parities.json").read_text())
    center, ell, direction = [column(raw[k]) for k in ("point","ell","direction")]
    weights = [list(map(arb,row)) for row in raw["weights"]]
    data = [gram(k) for k in ("even256","odd256")]
    eps = arb(2947377)/10**8
    witness(data,center,weights,eps+arb(1)/10**8)
    # Exclude both tails from the even flux alone.
    assert all(t.is_zero() for t in ell.entries()[:10])
    _,L,_,f,_,ff = data[0]
    d0 = L.solve(f)
    eta = column(ell.entries()[10:])
    dist = ff*(eps**2-1)+dot(f,d0)
    drift = dot(eta,d0-column(center.entries()[10:]))
    end = abs(drift)+(dist*dot(eta,L.solve(eta))).sqrt()
    print("even flux requires |s| below",end.str(9))
    assert end < arb("0.005")

    bounds = [0,10,70,500,1500,3000,5000]
    for sign in (-1,1):
        for i,step in enumerate((0,10,80,360,0,0)):
            t = center+direction*(arb(sign*step)/10**6)
            extra = None if i<4 else multipliers(raw["extra"][i-4],sign)
            (A,u,k),(B,v,h) = [dual(g,t,w,extra) for g,w in zip(data,weights)]
            q = k+h-eps**2*sum(map(sum,weights))
            a,b,c = sliced(A+B,u+v,q,ell,center)
            assert c < 0
            limits = [sign*p for p in bounds[i:i+2]]
            margins = [a+b*s+c*s*s for s in (arb(p)/10**6 for p in limits)]
            print("from/to /1e6",*limits,"margins",*(x.str(6) for x in margins))
            assert min(margins)>0


if __name__ == "__main__":
    ctx.prec = 192
    check()
