"""[numerical] Fermi points, margins, Fermi-point couplings, first-order HF shifts and
near-resonant RG for the n=2 logical model at the physical controls (model.py).
Writes rg_hf.json."""
import json, itertools, time
import numpy as np
from scipy.optimize import brentq
import model as M

t0 = time.time()
TWOPI = 2 * np.pi
wrap = lambda x: (x + np.pi) % TWOPI - np.pi


def fermi_points(hsym, mu=0.0, ngrid=400001):
    ks = np.linspace(-np.pi, np.pi, ngrid)
    e = np.linalg.eigvalsh(hsym(ks))
    pts = []
    for b in range(2):
        f = lambda k: np.linalg.eigvalsh(hsym(np.array([k])))[0, b] - mu
        s = np.sign(e[:, b] - mu)
        for i in np.where(s[1:] != s[:-1])[0]:
            k = brentq(f, ks[i], ks[i + 1], xtol=1e-15)
            h = 1e-7
            v = (f(k + h) - f(k - h)) / (2 * h)
            w, vec = np.linalg.eigh(hsym(np.array([k])))
            pts.append(dict(k=k, band=b, v=v, vec=vec[0][:, b]))
    pts.sort(key=lambda p: p['k'])
    return pts


def margins(pts):
    ks = np.array([p['k'] for p in pts])
    F = len(ks)
    sep = min(abs(wrap(ks[i] - ks[j])) for i in range(F) for j in range(i + 1, F))
    sums = [(wrap(ks[i] + ks[j]), (i, j)) for i in range(F) for j in range(i, F)]
    gaps = []
    for (s1, p1), (s2, p2) in itertools.combinations(sums, 2):
        gaps.append((abs(wrap(s1 - s2)), p1, p2))
    gaps.sort()
    return sep, gaps


def amp(p, mode):
    """psi-field amplitude of c_{x+d,i} on Fermi point p (x=0 reference)."""
    d, i = mode
    return np.exp(1j * p['k'] * d) * p['vec'][i]


def quartic(pts, a, b, c, d):
    """Coefficient of psi_a^dag psi_b^dag psi_c psi_d (antisymmetrized assignment) per cell, units |T00|
    (multiply by t^2)."""
    tot = 0
    for W, p, q, r, s in M.TWOBODY:
        # c^dag_p c^dag_q c_r c_s ; assign (p,q)->(a,b) or (b,a) and (r,s)->(c,d) or (d,c)
        for (A, B, sg1) in ((a, b, 1), (b, a, -1)):
            for (C, Dd, sg2) in ((c, d, 1), (d, c, -1)):
                tot += sg1 * sg2 * W * np.conj(amp(pts[A], p)) * np.conj(amp(pts[B], q)) * amp(pts[C], r) * amp(pts[Dd], s)
    return tot


def main():
    res = {"units": "energies in t^12|T00| (|T00|=%.6e in t^12 units of the physical bond); lengths in cells; couplings multiply t^2" % M.D["abs_T00_physical_units_of_t12"]}
    pts = fermi_points(M.h_free)
    res["fermi_points"] = [dict(k=p['k'], band=p['band'], v=p['v'], weight_orb1=float(abs(p['vec'][1]) ** 2)) for p in pts]
    e = np.linalg.eigvalsh(M.h_free(np.linspace(-np.pi, np.pi, 200001)))
    res["band_ranges"] = [[float(e[:, b].min()), float(e[:, b].max())] for b in range(2)]
    sep, gaps = margins(pts)
    res["nearest_branch_separation"] = sep
    res["pair_sum_gaps_smallest5"] = [[g, list(p1), list(p2)] for g, p1, p2 in gaps[:5]]
    Dps = gaps[0][0]
    res["pair_sum_min_gap"] = Dps
    # ---- couplings in the Fermi-point basis (per t^2)
    F = len(pts)
    g = np.zeros((F, F))
    for a in range(F):
        for b in range(F):
            if a != b:
                # psi_a^dag psi_b^dag psi_b psi_a = rho_a rho_b ; H contains sum_{a<b} g_ab rho_a rho_b
                g[a, b] = quartic(pts, a, b, b, a).real
    res["forward_g_ab_per_t2"] = g.tolist()
    # all (near-)resonant non-forward quartics, sorted by momentum mismatch
    nonfwd = []
    for a, b in itertools.combinations(range(F), 2):
        for c, d in itertools.combinations(range(F), 2):
            if {a, b} == {c, d}:
                continue
            mis = abs(wrap(pts[a]['k'] + pts[b]['k'] - pts[c]['k'] - pts[d]['k']))
            nonfwd.append((mis, (a, b, c, d), abs(quartic(pts, a, b, c, d))))
    nonfwd.sort()
    res["nonforward_quartics_smallest_mismatch"] = [[m, list(q), amp_] for m, q, amp_ in nonfwd[:6]]
    # exact resonance check: none with mismatch < 1e-9
    res["exactly_resonant_nonforward_count"] = sum(1 for m, _, _ in nonfwd if m < 1e-9)
    # ---- near-resonant pair tunnelling (the Cooper channel between time-reversal partners)
    mis, (a, b, c, d), Jabs = nonfwd[0]
    vs = np.array([p['v'] for p in pts])
    q = np.zeros(F); q[a] += 1; q[b] += 1; q[c] -= 1; q[d] -= 1
    delta = 0.0
    for i in range(F):
        for j in range(i + 1, F):
            if np.sign(vs[i]) != np.sign(vs[j]):
                delta += g[i, j] * q[i] * q[j] / (np.pi * (abs(vs[i]) + abs(vs[j])))
    vbar = np.mean(np.abs(vs))
    Jdimless = Jabs / (2 * np.pi * vbar)  # per t^2
    Lambda0 = 0.1  # [assumption] momentum cutoff for linearization (rad/cell), see README
    lstar = np.log(Lambda0 / mis)
    res["pair_tunnelling"] = dict(
        branches=[a, b, c, d], momentum_mismatch=mis, J_abs_per_t2=Jabs,
        J_dimless_per_t2=Jdimless, scaling_dim_shift_per_t2=delta,
        Lambda0=Lambda0, RG_time_until_mismatch_resolved=lstar,
        note="J relevant iff scaling_dim_shift<0; dimensionless J~J/(2 pi vbar)")
    # thresholds in t: |J~| lstar = 0.1 and |delta| lstar = 0.1
    res["t_threshold_J_lstar_0.1"] = float(np.sqrt(0.1 / (Jdimless * lstar)))
    res["t_threshold_delta_lstar_0.1"] = float(np.sqrt(0.1 / (abs(delta) * lstar))) if delta else None
    # dimensionless forward couplings
    gt = np.zeros((F, F))
    for i in range(F):
        for j in range(F):
            if i != j:
                gt[i, j] = g[i, j] / (np.pi * (abs(vs[i]) + abs(vs[j])))
    res["forward_g_dimless_per_t2_max"] = float(np.abs(gt).max())
    res["t_threshold_forward_dimless_0.1"] = float(np.sqrt(0.1 / np.abs(gt).max()))
    # ---- first-order HF shifts of Fermi points at mu = 0 (free sea)
    Gfun, filling = M.make_G(M.h_free)
    res["free_filling_per_cell"] = filling
    sig = lambda k: M.h4_onebody_symbol(k) + M.hf_symbol(k, Gfun)
    dk = []
    for p in pts:
        s = sig(np.array([p['k']]))[0]
        e1 = np.real(np.conj(p['vec']) @ s @ p['vec'])
        dk.append(-e1 / p['v'])
    dk = np.array(dk)
    res["HF_first_order_energy_shift_per_t2"] = [float(-x * p['v']) for x, p in zip(dk, pts)]
    res["HF_first_order_dk_per_t2"] = dk.tolist()
    # split: one-body H4 part vs two-body HF part, at each Fermi point
    res["HF_split_onebody_twobody_per_t2"] = [
        [float(np.real(np.conj(p['vec']) @ M.h4_onebody_symbol(np.array([p['k']]))[0] @ p['vec'])),
         float(np.real(np.conj(p['vec']) @ M.hf_symbol(np.array([p['k']]), Gfun)[0] @ p['vec']))] for p in pts]
    mx = np.abs(dk).max()
    # pair-sum change: worst |dk_a+dk_b-dk_c-dk_d| over the pair-sum differences
    ks = np.array([p['k'] for p in pts])
    worst = 0
    for i, j in itertools.combinations_with_replacement(range(F), 2):
        for k_, l in itertools.combinations_with_replacement(range(F), 2):
            worst = max(worst, abs(dk[i] + dk[j] - dk[k_] - dk[l]))
    res["HF_max_pair_sum_change_per_t2"] = float(worst)
    # the actually relevant: change of the smallest gap
    (g0, p1, p2) = gaps[0]
    res["HF_change_of_min_pair_sum_gap_per_t2"] = float(abs(dk[p1[0]] + dk[p1[1]] - dk[p2[0]] - dk[p2[1]]))
    res["t_margin_branch_sep"] = float(np.sqrt(sep / 2 / mx))
    res["t_margin_pair_sum_gap_over_4"] = float(np.sqrt(Dps / 4 / mx))
    # band-edge margin: the low-energy band extrema are |e| ~ 3.6e-5; shift must stay below
    emin = min(abs(x) for r in res["band_ranges"] for x in r)
    shifts = np.abs(res["HF_first_order_energy_shift_per_t2"]).max()
    res["t_margin_band_edge"] = float(np.sqrt(emin / shifts))
    # ---- self-consistent HF at mu=0 for a scan of t
    scan = []
    for tt in [1e-7, 3e-7, 1e-6, 3e-6, 1e-5, 3e-5, 1e-4]:
        G, fill = M.make_G(M.h_free, nk=4000)
        for it in range(200):
            hs = lambda k, G=G: M.h_free(k) + tt ** 2 * (M.h4_onebody_symbol(k) + M.hf_symbol(k, G))
            Gn, filln = M.make_G(hs, nk=4000)
            diff = max(np.abs(Gn(d) - G(d)).max() for d in (-1, 0, 1))
            G = lambda d, Gn=Gn, Go=G: 0.5 * Gn(d) + 0.5 * Go(d)  # damped
            if diff < 1e-9:
                break
        hs = lambda k, G=Gn: M.h_free(k) + tt ** 2 * (M.h4_onebody_symbol(k) + M.hf_symbol(k, G))
        fp = fermi_points(hs, ngrid=200001)
        scan.append(dict(t=tt, iters=it + 1, converged=bool(diff < 1e-9), filling=filln,
                         n_fermi_points=len(fp), k=[p['k'] for p in fp], v=[p['v'] for p in fp]))
        print(scan[-1]['t'], scan[-1]['n_fermi_points'], scan[-1]['filling'], scan[-1]['converged'], flush=True)
    res["selfconsistent_HF_scan"] = scan
    res["runtime_s"] = time.time() - t0
    json.dump(res, open(M.HERE / "rg_hf.json", "w"), indent=1, default=float)
    print(json.dumps({k: v for k, v in res.items() if k != "selfconsistent_HF_scan"}, indent=1, default=float))


if __name__ == "__main__":
    main()
