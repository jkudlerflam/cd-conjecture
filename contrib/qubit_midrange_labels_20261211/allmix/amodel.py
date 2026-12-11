"""All-residue mixing test: eps^6 constrained model K_m (manybody/model.py) split into parts
    H = H0 + J*XL + Js*XS + J2*X02 + sum_g dV_g * D_g
  H0  : K_m + 2tN (hops by m, default V(g)), threshold mu6=-2t
  XL  : derived long exchange (q=1: {x,x+5}<->{x+1,x+8},{x-3,x+4}; q=3: {x,x+5}<->{x+2,x+9},{x-4,x+3})
  XS  : q=3 short exchange {x,x+5}<->{x-1,x+6}
  X02 : q=1 residue 0<->2 swap = pair translation by 2 at gap 6: {x,x+6}<->{x-2,x+4}
        (ordercount gadget q1_Rprime_swap02_R7; span 9)
  D_g : number of consecutive gaps equal to g (diagonal contact energies)
Forward amplitude convention as in manybody/model.py: H contains -J*[forward] - conj(J)*[reverse].
Sectors: residue composition x T^m momentum index k.  Reuses enum_reps from manybody/model.py."""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'manybody'))
import numpy as np
from scipy import sparse
from model import params, enum_reps, gap_ok, gaps_of, mask_of, positions, compositions, moves_list

FAM = {1: {'XL': [(5, 1, 3), (5, -3, -1)], 'X02': [(6, -2, -2)]},
       3: {'XL': [(5, 2, 4), (5, -4, -2)], 'XS': [(5, -1, 1)]}}
DG = (3, 4, 5, 6, 7, 8, 9, 10)

def build(q, L, compo, kidx, reps=None):
    p = params(q); m, t = p['m'], p['t']; N = sum(compo); P = L // m
    reps = reps if reps is not None else enum_reps(L, m, N, compo)
    basis = [r for r, per in reps.items() if (kidx * per) % P == 0]
    index = {r: i for i, r in enumerate(basis)}; n = len(basis)
    K = 2 * np.pi * kidx / P; full = (1 << L) - 1
    def rep_of(s):
        best, bl = None, 0
        for k in range(P):
            sh = (m * k) % L
            r = ((s << sh) | (s >> (L - sh))) & full if sh else s
            if best is None or r < best: best, bl = r, k
        return best, -bl
    def valid(ys):
        zs = sorted(ys)
        if len(set(zs)) != len(zs): return False
        if len(zs) == 1: return True
        return all(gap_ok(g, m) for g in gaps_of(zs, L))
    fams = {f: moves_list(v) for f, v in FAM[q].items()}
    trip = {f: ([], [], []) for f in ['H0'] + list(fams)}
    dg = {g: np.zeros(n) for g in DG}
    for a, r in enumerate(basis):
        xs = positions(r, L)
        e = 2 * t * N
        gs = gaps_of(xs, L) if N >= 2 else []
        for g in gs:
            e += p['V'].get(g, 0.0)
            if g in dg: dg[g][a] += 1
        R, C, Vv = trip['H0']; R.append(a); C.append(a); Vv.append(e)
        def add(fam, amp, ys):
            b_r, l = rep_of(mask_of(ys)); b = index.get(b_r)
            if b is None: return
            R, C, Vv = trip[fam]; R.append(b); C.append(a)
            Vv.append(amp * np.exp(1j * K * l) * np.sqrt(reps[r] / reps[b_r]))
        for i in range(N):
            for d in (m, -m):
                ys = list(xs); ys[i] = (ys[i] + d) % L
                if valid(ys): add('H0', -t, ys)
        if N >= 2:
            for i in range(N):
                x, y = xs[i], xs[(i + 1) % N]; g = (y - x) % L
                for f, mv in fams.items():
                    for (g0, d1, d2, fwd) in mv:
                        if g != g0: continue
                        ys = list(xs); ys[i] = (x + d1) % L; ys[(i + 1) % N] = (y + d2) % L
                        if valid(ys): add(f, -1.0, ys)   # unit amplitude, forward & reverse real
    out = {}
    for f, (R, C, Vv) in trip.items():
        M = sparse.coo_matrix((Vv, (R, C)), shape=(n, n), dtype=complex).tocsr()
        if (not n) or M.nnz == 0 or abs(M.imag).max() < 1e-12: M = M.real.astype(float)
        out[f] = M
    for g in DG: out[f'D{g}'] = sparse.diags(dg[g])
    out['n'] = n
    return out

def assemble(parts, J=0.0, Js=None, J2=0.0, dV=None, t=1.0):
    """Couplings in units of t (J, Js, J2 multiply t); dV in units of t."""
    H = parts['H0'].copy()
    if 'XL' in parts: H = H + (J * t) * parts['XL']
    if 'XS' in parts: H = H + ((J if Js is None else Js) * t) * parts['XS']
    if 'X02' in parts: H = H + (J2 * t) * parts['X02']
    for g, v in (dV or {}).items(): H = H + (v * t) * parts[f'D{g}']
    return H

def lowest(H, k=2):
    from scipy.sparse.linalg import eigsh
    n = H.shape[0]
    if n == 0: return np.array([np.inf])
    if n <= 1200: return np.linalg.eigvalsh(H.toarray())[:k]
    return np.sort(eigsh(H, k=k, which='SA', tol=1e-9)[0])
