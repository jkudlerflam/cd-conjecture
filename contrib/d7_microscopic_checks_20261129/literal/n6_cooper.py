"""Reciprocal five-channel Cooper matrix of the physical n=6 quartic.

Evaluate at previously certified angles. Use spectral projectors, with no
eigenvector phase choices or cancellation of tiny slopes in binary64.
"""
import argparse
from decimal import Decimal as D, localcontext
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
import hashlib
import json
from pathlib import Path

import numpy as np


ZERO = (D(0),D(0))
ONE = (D(1),D(0))


def ld(v):
    q = Fraction(v)
    return D(q.numerator)/D(q.denominator)


def add(z,w):
    return z[0]+w[0], z[1]+w[1]


def mul(z,w):
    return z[0]*w[0]-z[1]*w[1], z[0]*w[1]+z[1]*w[0]


def scale(z,x):
    return z[0]*x, z[1]*x


def det(mat):
    """Laplace expansion, sharing each remaining column subset."""
    n = len(mat)
    @lru_cache(None)
    def cofactor(mask):
        if not mask:
            return ONE
        row = n-mask.bit_count()
        result = ZERO
        left = mask
        sign = 1
        while left:
            bit = left & -left
            v = mul(mat[row][bit.bit_length()-1],cofactor(mask^bit))
            result = add(result,scale(v,sign))
            sign = -sign
            left ^= bit
        return result
    return cofactor((1<<n)-1)


def adjugate(mat):
    n = len(mat)
    return [[scale(det([[mat[r][k] for k in range(n) if k!=i]
                        for r in range(n) if r!=j]), (-1)**(i+j))
             for j in range(n)] for i in range(n)]


def near_zero_eigenpair(h):
    n = len(h)
    energy = D(0)
    for _ in range(4):
        shifted = [[add(h[i][j],(-energy,0)) if i==j else h[i][j]
                    for j in range(n)] for i in range(n)]
        numerator = adjugate(shifted)
        trace = sum(numerator[i][i][0] for i in range(n))
        energy += det(shifted)[0]/trace
    projector = [[scale(z,1/trace) for z in row] for row in numerator]
    residual = D(0)
    for i in range(n):
        for j in range(n):
            t = scale(projector[i][j],-energy)
            for k in range(n):
                t = add(t,mul(h[i][k],projector[k][j]))
            residual = max(residual,abs(t[0])+abs(t[1]))
    return energy,projector,residual


def read_real(raw):
    assert all(y==0 for row in raw["imag"] for y in row)
    return [[D.from_float(v) for v in row] for row in raw["real"]]


def input_matrices(data, cert):
    n = 6
    def weights(r):
        u = [(2-r)/16,D(1)/8,(2+r)/16]
        return u + [D(1)/4] + u[::-1]
    # Take the algebraic clock directly in decimal arithmetic.
    w = weights(D(2).sqrt())
    c = cert["controls"]
    assert c["kappaL"][1]=="0" and c["kappaR"][1]=="0"
    kl,kr = D(c["kappaL"][0]),D(c["kappaR"][0])
    source = [[D(0)]*n for _ in range(n)]
    for i in range(n):
        source[i][i] = D(c["mu"])+D(c["eta"])*sum(w[i+1:])
        if i<n-1:
            v = kl*sum(w[i+2:])+kr*sum(w[:i+1])
            source[i][i+1]=source[i+1][i]=v
    reference = [[ld(x) for x in row] for row in cert["T_dyadic_centre"]]
    physical = read_real(data["physical_control_projection"]["onsite"])
    shift = read_real(data["combined_onsite_over_alpha4"])
    total = [[physical[i][j]+(shift[i][j]+shift[j][i])/2 for j in range(n)] for i in range(n)]
    hopping = read_real(data["T_over_alpha4"])
    assert all(physical[i][j]==physical[j][i] for i in range(n) for j in range(n))
    return (source,reference),(total,hopping)


def at_root(record,m,t):
    ab = [ld(v) for v in record["bracket"]]
    q = sum(ab)/2
    if record["chart"]=="cot":
        q = 1/q
    else:
        assert record["chart"]=="tan"
    cosk,sink = (1-q*q)/(1+q*q),2*q/(1+q*q)
    n = len(m)
    h = [[(m[i][j]+cosk*(t[i][j]+t[j][i]),sink*(t[i][j]-t[j][i])) for j in range(n)]
         for i in range(n)]
    hp = [[(-sink*(t[i][j]+t[j][i]),cosk*(t[i][j]-t[j][i])) for j in range(n)]
          for i in range(n)]
    e,p,res = near_zero_eigenpair(h)
    slope = sum(mul(p[j][i],hp[i][j])[0] for i in range(n) for j in range(n))
    wedge_imag = []
    for i,j in combinations(range(2*n),2):
        # (i,j) upper exterior basis, with plane phases (1,e^ik).
        dcell = i//n-j//n
        phase = ONE if dcell==0 else (cosk,dcell*sink)
        wedge_imag.append(2*mul(phase,p[i%n][j%n])[1])
    return e,slope,res,wedge_imag


def evaluate(data,cert,digits):
    with localcontext() as ctx:
        ctx.prec = digits
        source,measured = input_matrices(data,cert)
        records = sorted((r for r in cert["roots"] if r["k"]>0),key=lambda r:r["k"])
        pair = read_real(data["order4"]["quartic"])
        alpha = D.from_float(data["alpha4"])
        results = {}
        for name,(m,t) in (("certificate_T",source),("literal_T",measured)):
            modes = [at_root(q,m,t) for q in records]
            v = [mode[3] for mode in modes]
            wt = [[sum(w*x for x,w in zip(row,vec))/alpha for row in pair] for vec in v]
            cooper = [[sum(x*y for x,y in zip(v[i],wt[j])) for j in range(len(v))] for i in range(len(v))]
            results[name] = dict(positive_k=[r["k"] for r in records], slopes_tau=[float(s[1]) for s in modes],
                                 near_zero_energies_tau=[float(s[0]) for s in modes],
                                 eigenprojector_residual_tau=float(max(s[2] for s in modes)),
                                 max_slope_deviation_from_peer=float(max(abs(x[1]-D.from_float(r["physical_slope_decimal"]))
                                                        for x,r in zip(modes,records))),
                                 signed_Cooper_per_g2_tau=[[float(x) for x in row] for row in cooper],
                                 matrix_hermiticity_error=float(max(abs(cooper[i][j]-cooper[j][i])
                                                                   for i in range(5) for j in range(5))))
        te = max(abs(a-b) for aa,bb in zip(source[1],measured[1]) for a,b in zip(aa,bb))
        me = max(abs(a-b) for aa,bb in zip(source[0],measured[0]) for a,b in zip(aa,bb))
        return results,float(te),float(me)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("literal",type=Path)
    ap.add_argument("certificate",type=Path)
    ap.add_argument("--output",type=Path,required=True)
    args = ap.parse_args()
    data, = json.loads(args.literal.read_text())["cases"]
    cert = json.loads(args.certificate.read_text())
    assert data["inputs"]["n"]==cert["controls"]["n"]==6
    assert data["inputs"]["mass"]==float(cert["controls"]["mass"])
    c = cert["controls"]
    assert data["controls_tau"]==dict(mu=float(c["mu"]),eta=float(c["eta"]),kL_re=float(c["kappaL"][0]),
        kL_im=float(c["kappaL"][1]),kR_re=float(c["kappaR"][0]),kR_im=float(c["kappaR"][1]))
    assert data["inputs"]["charges"]==[0,1,2] and not data["full_fock"]
    assert data["inputs"]["walk_phases_rad"]=={"A":[0,0],"B":[0,0]}
    assert data["inputs"]["port"]=={"AB":[-1,0],"BA":[1,0]} and data["inputs"]["conversion_phase_rad"]==0
    assert data["code_states"]==79 and data["band"]["detected_crossings"] is None
    assert cert["simple_real_momenta"]==10 and cert["reciprocal"]
    groups,dt,dm = evaluate(data,cert,80)
    repeat,_,_ = evaluate(data,cert,45)
    mat = np.array(groups["certificate_T"]["signed_Cooper_per_g2_tau"])
    physical = np.array(groups["literal_T"]["signed_Cooper_per_g2_tau"])
    again = np.array(repeat["certificate_T"]["signed_Cooper_per_g2_tau"])
    off = mat[np.triu_indices(5,1)]
    record = dict(n=6,mass=c["mass"],inputs_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                  for p in (args.literal,args.certificate)}, physical_d=7, code_states=79, total_payloads=4096,
                  total_active_words=sum(b["excited_words"] for b in data["charge_blocks"]),precision_digits=[45,80],
                  source_T_centre_spectral_error=float(Fraction(cert["T_centre_error_spectral_upper"])),
                  max_literal_T_entry_error=dt,max_literal_onsite_entry_error=dm,
                  max_relative_solve_residual=max(max(b["relative_solve_residuals"]) for b in data["charge_blocks"]),
                  gram_error=max(b["gram_error"] for b in data["charge_blocks"]),
                  k4_two_particle_norm_over_alpha4=data["order4"]["two_particle_quartic_norm"]/data["alpha4"],
                  channel_convention="Increasing positive k; creation pair (+k,-k), u(-k)=conjugate u(k), wave=(u,exp(ik)u).",
                  normalization="signed matrix per g^2*tau; tau=lambda^2*g^2*alpha4. No volume, velocity or 2pi factor.",
                  groups=groups,precision_repeat_max_matrix_difference=float(max(abs((mat-again).ravel()))),
                  physical_vs_cert_matrix_max_difference=float(max(abs((mat-physical).ravel()))),
                  min_abs_offdiagonal=float(min(abs(off))),max_abs_offdiagonal=float(max(abs(off))),
                  eigenvalues_Cooper_per_g2_tau=np.linalg.eigvalsh((mat+mat.T)/2).tolist())
    args.output.write_text(json.dumps(record,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
