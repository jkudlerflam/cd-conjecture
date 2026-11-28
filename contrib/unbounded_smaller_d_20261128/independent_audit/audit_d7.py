#!/usr/bin/env python3
"""Independent literal/Fock audit of the seven-state counterterm seed.

This does not import the candidate author's code or earlier model builders.
Small n=2 algebra only by default.  Any n=3 run belongs on IAS.
Author: OpenAI Codex, gpt-6-astra, reasoning max, 2026-11-28.
"""
from __future__ import annotations

import argparse
from fractions import Fraction as F
import hashlib
import itertools
import json
import math
from pathlib import Path
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import brentq


LETTERS = ("L0", "L1", "R0", "R1", "W", "A", "B")
CHARGE = dict(zip(LETTERS, (0, 2, 0, 2, 0, -1, 1)))


def independent_rules():
    """Directed matrix units; all their adjoints are also present."""
    rules = []
    for bit in (0, 1):
        for head in ("W", "A", "B"):
            amp = -((-1) ** bit if head == "A" else 1)
            rules.append(((head, f"R{bit}"), (f"L{bit}", head), amp, "walk"))
    rules.extend([
        (("W", "W"), ("B", "A"), 1, "port"),
        (("W", "W"), ("A", "B"), -1, "port"),
        (("A", "R1"), ("B", "R0"), 1, "conversion"),
        (("L0", "L1"), ("L1", "L0"), 1, "LL swap"),
        (("R0", "R1"), ("R1", "R0"), 1, "RR swap"),
    ])
    return rules


def invariants(word):
    is_l = lambda x: x.startswith("L")
    is_r = lambda x: x.startswith("R")
    return (
        tuple(int(is_l(word[j]) and is_r(word[j + 1])) for j in range(3)),
        tuple(int(not is_l(word[j]) and not is_r(word[j + 1])) for j in range(3)),
        sum(CHARGE[x] for x in word),
        sum(x in ("W", "A", "B") for x in word),
    )


def local_audit():
    checked = 0
    failures = []
    for inp, out, amp, name in independent_rules():
        for before, after in ((inp, out), (out, inp)):
            for left, right in itertools.product(LETTERS, repeat=2):
                source = (left,) + before + (right,)
                target = (left,) + after + (right,)
                checked += 1
                if invariants(source) != invariants(target):
                    failures.append((name, source, target))
    assert not failures, failures
    return {"d": 7, "directed_rules_before_adjoint": len(independent_rules()),
            "four_site_contexts_tested": checked, "failures": failures,
            "invariants": ["each LR pair indicator", "each frozen boundary B_i", "additive Q", "head number"]}


def frac_inverse(mat):
    n = len(mat)
    a = [[F(x) for x in row] + [F(i == j) for j in range(n)] for i, row in enumerate(mat)]
    for c in range(n):
        p = next(i for i in range(c, n) if a[i][c])
        a[c], a[p] = a[p], a[c]
        scale = a[c][c]
        a[c] = [x / scale for x in a[c]]
        for i in range(n):
            if i != c and a[i][c]:
                scale = a[i][c]
                a[i] = [x - scale * y for x, y in zip(a[i], a[c])]
    inv = [row[n:] for row in a]
    assert all(sum(F(mat[i][k]) * inv[k][j] for k in range(n)) == F(i == j)
               for i in range(n) for j in range(n))
    return inv


def exact_hopping(n=2):
    """Independent rational evaluation of the point-source pair resolvent."""
    s = n + 1
    dim = s * s
    mat = [[0] * dim for _ in range(dim)]
    for i, j in itertools.product(range(s), repeat=2):
        row = i * s + j
        mat[row][row] = 4
        for ii, jj in ((i-1, j), (i+1, j), (i, j-1), (i, j+1)):
            if 0 <= ii < s and 0 <= jj < s:
                mat[row][ii*s+jj] = -1
    r = frac_inverse(mat)
    source = n * s
    x = [r[i][source] for i in range(dim)]
    out = []
    for i in range(n):
        row = []
        for j in range(n):
            row.append(-2 * sum(x[i*s+b] * r[i*s+b][a*s+j] * x[a*s+j]
                                for a in range(s) for b in range(s)))
        out.append(row)
    return out


def fock_bits(m):
    return list(itertools.product((0, 1), repeat=m))


def jw_quadratic(h, const, bits):
    ix = {b: i for i, b in enumerate(bits)}
    out = np.eye(len(bits), dtype=complex) * const
    for col, b in enumerate(bits):
        for j in range(len(b)):
            if not b[j]:
                continue
            sign = (-1) ** sum(b[:j])
            z = list(b)
            z[j] = 0
            for i in range(len(b)):
                if z[i]:
                    continue
                y = z.copy()
                y[i] = 1
                out[ix[tuple(y)], col] += sign * (-1) ** sum(z[:i]) * h[i, j]
    return out


def fock_decompose(k, bits):
    m = len(bits[0])
    zero = bits.index((0,) * m)
    singles = [bits.index(tuple(int(i == j) for i in range(m))) for j in range(m)]
    const = k[zero, zero]
    one = k[np.ix_(singles, singles)] - const * np.eye(m)
    quadratic = jw_quadratic(one, const, bits)
    pairs = list(itertools.combinations(range(m), 2))
    pairix = [bits.index(tuple(int(i in p) for i in range(m))) for p in pairs]
    w = (k - quadratic)[np.ix_(pairix, pairix)]
    out = quadratic.copy()
    ix = {b: i for i, b in enumerate(bits)}
    for col, b in enumerate(bits):
        for p, (j, l) in enumerate(pairs):
            if not b[j] or not b[l]:
                continue
            y = list(b)
            sign = (-1) ** sum(y[:j]); y[j] = 0
            sign *= (-1) ** sum(y[:l]); y[l] = 0
            for q, (i, kindex) in enumerate(pairs):
                if y[i] or y[kindex]:
                    continue
                z = y.copy()
                sign2 = (-1) ** sum(z[:kindex]); z[kindex] = 1
                sign2 *= (-1) ** sum(z[:i]); z[i] = 1
                out[ix[tuple(z)], col] += sign * sign2 * w[q, p]
    return const, one, w, quadratic, out


def literal_fock(n):
    """Build the excited two-cell matrices from literal physical words.

    A uses -(-1)^bit for each adjacent A/data walk.  Conversion flips
    exactly the physical bit immediately to the right of its head.
    No scalar formula, parity gauge, or author implementation is used.
    K is normalized by lambda^2 alpha^4, and g is expanded out.
    """
    bits = fock_bits(2*n)
    states = [(ha, hb, ja, jb, b) for ha, hb in itertools.product(("A", "B"), repeat=2)
              for ja, jb in itertools.product(range(n+1), repeat=2) for b in bits]
    index = {state: i for i, state in enumerate(states)}
    bindex = {b: i for i, b in enumerate(bits)}
    ar, ac, av, cr, cc, cv = [], [], [], [], [], []
    source = np.zeros((len(states), len(bits)))
    for col, state in enumerate(states):
        ha, hb, ja, jb, b = state
        ar.append(col); ac.append(col); av.append(4.0)  # two carriers, a=2 each
        heads, positions = (ha, hb), (ja, jb)
        if ja == n and jb == 0:
            if (ha, hb) == ("A", "B"): source[col, bindex[b]] = -1
            if (ha, hb) == ("B", "A"): source[col, bindex[b]] = 1
        for cell in (0, 1):
            j, head = positions[cell], heads[cell]
            for new_j in (j-1, j+1):
                if not 0 <= new_j <= n:
                    continue
                crossed = cell*n + min(j, new_j)
                amp = -((-1) ** b[crossed] if head == "A" else 1)
                ns = list(state); ns[2+cell] = new_j
                ar.append(index[tuple(ns)]); ac.append(col); av.append(amp)
            if j < n and ((head == "A" and b[cell*n+j]) or (head == "B" and not b[cell*n+j])):
                ns = list(state)
                ns[cell] = "B" if head == "A" else "A"
                nb = list(b); nb[cell*n+j] ^= 1; ns[4] = tuple(nb)
                cr.append(index[tuple(ns)]); cc.append(col); cv.append(1)
    a = sp.csc_matrix((av, (ar, ac)), shape=(len(states),)*2)
    c = sp.csc_matrix((cv, (cr, cc)), shape=a.shape)
    assert (a-a.T).nnz == 0 and (c-c.T).nnz == 0
    factor = spla.splu(a)
    x = factor.solve(source)
    ks = [-source.T @ x]
    solve_residual = float(np.max(np.abs(a @ x - source)))
    for _ in range(4):
        rhs = c @ x
        x = factor.solve(rhs)
        solve_residual = max(solve_residual, float(np.max(np.abs(a @ x - rhs))))
        ks.append(-source.T @ x)
    e2, h2, w2, gauss2, _ = fock_decompose(ks[2], bits)
    e4, h4, w4, gauss4, full4 = fock_decompose(ks[4], bits)
    return dict(n=n, states=len(states), bits=bits, ks=ks, h2=h2, h4=h4, w4=w4,
                K0_scalar_residual=float(np.max(np.abs(ks[0]-ks[0][0,0]*np.eye(len(bits))))),
                K1_max=float(np.max(np.abs(ks[1]))), K3_max=float(np.max(np.abs(ks[3]))),
                K2_gaussian_residual=float(np.max(np.abs(ks[2]-gauss2))),
                K4_quartic_residual=float(np.max(np.abs(ks[4]-full4))),
                K4_nonquadratic_norm=float(np.linalg.norm(ks[4]-gauss4, 2)),
                solve_residual=solve_residual)


def projected_physical_controls(n):
    """Project actual fields/swaps onto the orthonormal vacuum clock code."""
    bits = fock_bits(n)
    ix = {b: i for i, b in enumerate(bits)}
    v = [math.sqrt(2/(n+2))*math.sin(math.pi*(j+1)/(n+2)) for j in range(n+1)]
    out = {name: np.zeros((len(bits), len(bits)), complex)
           for name in ("N", "NL", "swapL", "swapR", "swapL_imag", "swapR_imag")}
    for col, b in enumerate(bits):
        for j in range(n+1):
            weight = v[j]**2
            word = tuple(f"L{x}" for x in b[:j]) + ("W",) + tuple(f"R{x}" for x in b[j:])
            out["N"][col,col] += weight*sum(x in ("L1", "R1") for x in word)
            out["NL"][col,col] += weight*word.count("L1")
            for p in range(n):
                pair = word[p:p+2]
                if pair in (("L0", "L1"), ("L1", "L0"), ("R0", "R1"), ("R1", "R0")):
                    nw = word[:p]+pair[::-1]+word[p+2:]
                    nb = tuple(int(x[1]) for x in nw if x != "W")
                    name = "swapL" if pair[0].startswith("L") else "swapR"
                    out[name][ix[nb],col] += weight
                    out[name+"_imag"][ix[nb],col] += weight*(1j if pair[0][1] == "0" else -1j)
    single = [bits.index(tuple(int(i==j) for i in range(n))) for j in range(n)]
    residuals = {}
    one = {}
    for name, mat in out.items():
        one[name] = mat[np.ix_(single,single)]
        residuals[name] = float(np.max(np.abs(mat-jw_quadratic(one[name], 0, bits))))
    return one, residuals


def rational_chiral_check(t, delta, pair_chord_floor):
    """Independent exact root-box and pair-sum check, in rational q=tan(k/2).

    Uses determinant evaluation directly, not the author's quartic builder.
    The leading q^4 coefficient is nonzero; four disjoint sign-changing
    boxes therefore contain all four simple real roots.
    """
    a = (t[0][1]-t[1][0])/2
    dett = t[0][0]*t[1][1]-t[0][1]*t[1][0]
    c = -4*dett
    center, radius = F(1,5), F(2,3)
    def polynomial(q):
        q2=q*q
        return c*(radius**2*(1+q2)**2-((1-center)-(1+center)*q2)**2) \
            -8*a*delta*q*(1+q2)-delta**2*(1+q2)**2
    leading = c*(radius**2-(1+center)**2)-delta**2
    assert leading != 0
    grid=[F(j,16) for j in range(-32,33)]
    boxes=[]
    for lo,hi in zip(grid[:-1],grid[1:]):
        flo,fhi=polynomial(lo),polynomial(hi)
        assert flo and fhi
        if flo*fhi >= 0:continue
        for _ in range(50):
            mid=(lo+hi)/2
            fm=polynomial(mid)
            assert fm
            if flo*fm<0:hi,fhi=mid,fm
            else:lo,flo=mid,fm
        boxes.append((lo,hi))
    assert len(boxes)==4
    roots=[]
    for lo,hi in boxes:
        q=(lo+hi)/2
        roots.append(((1-q*q)/(1+q*q),2*q/(1+q*q),hi-lo))
    products=[]
    for i in range(4):
        for j in range(i,4):
            x,y,r=roots[i];xx,yy,rr=roots[j]
            products.append(((i,j),x*xx-y*yy,x*yy+y*xx,r+rr))
    for (_,x,y,r),(_,xx,yy,rr) in itertools.combinations(products,2):
        assert (x-xx)**2+(y-yy)**2>(pair_chord_floor+r+rr)**2
    return dict(delta=str(delta), root_boxes=[[str(lo),str(hi)] for lo,hi in boxes],
                all_four_roots_simple_exact=True, all_ten_pair_sums_distinct_exact=True,
                certified_pair_chord_lower_bound=str(pair_chord_floor),
                pair_center_difference_derivative=str(8*a/(c*radius)))


def two_mode_data(t, w4):
    symmetric = (t+t.T)/2
    antisymmetric = (t-t.T)/2
    det = np.linalg.det(symmetric)
    tr = np.trace(symmetric)
    absolute = (tr*symmetric-2*det*np.eye(2))/math.sqrt(tr*tr-4*det)
    rho2 = antisymmetric[0,1]**2/(-det)
    center, radius = 1/5, 2/3
    x0 = (1-rho2)*center
    epsilon = 2*math.sqrt(rho2+(1-rho2)*(radius**2-rho2*center**2))
    m = epsilon*absolute-2*x0*symmetric
    eta = 2*(m[0,0]-m[1,1]); mu=m[0,0]-.75*eta; kappa=2*m[0,1]
    ks = np.array(sorted([-math.acos(center-radius), -math.acos(center+radius),
                          math.acos(center+radius), math.acos(center-radius)]))
    slopes, vecs, residuals = [], [], []
    for k in ks:
        h = m+t*np.exp(1j*k)+t.T*np.exp(-1j*k)
        dh = 1j*t*np.exp(1j*k)-1j*t.T*np.exp(-1j*k)
        ev, u = np.linalg.eigh(h)
        a = np.argmin(np.abs(ev))
        vecs.append(u[:,a]); slopes.append(float(np.real(u[:,a].conj() @ dh @ u[:,a])))
        residuals.append(float(abs(ev[a])))
    determinant_residual=0.0
    trace_min=math.inf
    for k in np.linspace(-math.pi, math.pi, 401):
        h=m+t*np.exp(1j*k)+t.T*np.exp(-1j*k)
        expected=4*(-det)*(1-rho2)*(radius**2-(math.cos(k)-center)**2)
        determinant_residual=max(determinant_residual,abs(np.linalg.det(h)-expected))
        trace_min=min(trace_min,float(np.trace(h).real))
    waves=[np.concatenate((u,np.exp(1j*k)*u)) for k,u in zip(ks,vecs)]
    pairs=list(itertools.combinations(range(4),2))
    def wedge(a,b):
        return np.array([waves[a][i]*waves[b][j]-waves[a][j]*waves[b][i] for i,j in pairs])
    def gamma(a,b,c,d):
        return np.vdot(wedge(a,b), w4 @ wedge(c,d))
    # Sorted roots have velocity signs (+,-,+,-), independently checked.
    assert np.array_equal(np.sign(slopes), [1,-1,1,-1]), slopes
    v1,v2=slopes[0],slopes[2]
    g1=float(gamma(0,3,0,3).real);g2=float(gamma(2,1,2,1).real)
    gx=float(gamma(0,1,0,1).real);gx2=float(gamma(2,3,2,3).real)
    j=gamma(0,3,2,1)
    d=g1/(2*math.pi*v1)+g2/(2*math.pi*v2)-2*gx/(math.pi*(v1+v2))
    b=1/(2*math.pi**2*v1*v2)+2/(math.pi**2*(v1+v2)**2)
    y=math.sqrt(b)*abs(j)
    sums=[]
    for i in range(4):
        for j2 in range(i,4):
            sums.append(((i,j2),np.exp(1j*(ks[i]+ks[j2]))))
    collisions=[]
    gaps=[]
    for (p,z),(q,zz) in itertools.combinations(sums,2):
        if abs(z-zz)<1e-10: collisions.append([p,q])
        else:gaps.append(abs(z-zz))
    chirals=[]
    for delta in (1e-6,1e-4):
        mchiral=m.astype(complex)+np.array([[0,1j*delta],[-1j*delta,0]])
        coeff=-4*np.linalg.det(t)
        aa=antisymmetric[0,1]
        def determinant_formula(k):
            return coeff*(radius**2-(math.cos(k)-center)**2)-4*aa*delta*math.sin(k)-delta**2
        chroots=[brentq(determinant_formula,k-.2,k+.2,xtol=5e-15) for k in ks]
        chslopes=[]
        chresid=[]
        detresid=0.0
        for k in chroots:
            h=mchiral+t*np.exp(1j*k)+t.T*np.exp(-1j*k)
            dh=1j*t*np.exp(1j*k)-1j*t.T*np.exp(-1j*k)
            ev,u=np.linalg.eigh(h);which=np.argmin(abs(ev))
            chslopes.append(float(np.real(np.vdot(u[:,which],dh@u[:,which]))))
            chresid.append(float(abs(ev[which])))
        for k in np.linspace(-math.pi,math.pi,401):
            h=mchiral+t*np.exp(1j*k)+t.T*np.exp(-1j*k)
            detresid=max(detresid,abs(np.linalg.det(h)-determinant_formula(k)))
        pairphases=[np.exp(1j*(chroots[i]+chroots[j])) for i in range(4) for j in range(i,4)]
        pairgap=min(abs(z-zz) for z,zz in itertools.combinations(pairphases,2))
        rootgap=min(abs(np.exp(1j*k)-np.exp(1j*kk)) for k,kk in itertools.combinations(chroots,2))
        chirals.append(dict(delta=delta,physical_imaginary_kappa=2*delta,roots=chroots,
                            slopes=chslopes,root_residual=max(chresid),
                            determinant_identity_residual=float(detresid),
                            minimum_pair_sum_chord=float(pairgap),minimum_root_chord=float(rootgap)))
    return dict(T=t.tolist(), M=m.tolist(), symmetric_determinant=float(det),rho_squared=float(rho2),
                controls=dict(mu=float(mu),eta=float(eta),kappa=float(kappa)),
                root_cosines=["-7/15","13/15"],roots=ks.tolist(), slopes=slopes,
                root_residual=max(residuals), determinant_identity_residual=float(determinant_residual),
                trace_min_grid=trace_min,pair_sum_collisions=collisions,other_pair_sum_min_chord=min(gaps),
                quartic=dict(v1=v1,v2=v2,G1=g1,G2=g2,Gx=gx,Gx_crosscheck=gx2,
                             pair_transfer_magnitude=float(abs(j)),D=d,Y=y,D_minus_Y=d-y),
                chiral_seeds=chirals)


def run(n):
    start=time.perf_counter()
    out={"model":"gpt-6-astra","reasoning":"max","scope":"independent finite local/Fock algebra, not a CFT or all-n result", "n":n}
    out["local_audit"]=local_audit()
    exact=exact_hopping(n)
    out["exact_T"]=[[str(x) for x in row] for row in exact]
    literal=literal_fock(n)
    t=literal["h2"][:n,n:]
    texact=np.array(exact,dtype=float)
    assert np.max(np.abs(t-texact)) < 1e-11 * np.max(np.abs(texact))
    for key in ("K0_scalar_residual", "K1_max", "K3_max", "K2_gaussian_residual", "K4_quartic_residual", "solve_residual"):
        assert literal[key] < 1e-12, (key, literal[key])
    out["literal_fock"]={key:value for key,value in literal.items() if key not in ("bits","ks","h2","h4","w4")}
    out["literal_fock"]["T_scalar_matching_residual"]=float(np.max(np.abs(t-texact)))
    out["literal_fock"]["combined_onsite_max"]=float(np.max(np.abs(literal["h2"][:n,:n]+literal["h2"][n:,n:])))
    controls, residuals=projected_physical_controls(n)
    assert max(residuals.values()) < 1e-12
    out["physical_projection"]={name:{"real":mat.real.tolist(),"imag":mat.imag.tolist()} for name,mat in controls.items()}
    out["physical_projection"]["full_Fock_residuals"]=residuals
    if n==2:
        out["two_mode_seed"]=two_mode_data(texact,literal["w4"])
        out["K4_quartic_matrix"]=literal["w4"].real.tolist()
        out["exact_chiral_checks"]=[rational_chiral_check(exact,F(1,1000000),F(1,500)),
                                   rational_chiral_check(exact,F(1,10000),F(1,4))]
    out["runtime_seconds"]=time.perf_counter()-start
    out["source_sha256"]=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    return out


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--n",type=int,default=2)
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    result=run(args.n)
    encoded=json.dumps(result,indent=2)
    if args.output:args.output.write_text(encoded+"\n")
    print(encoded)
