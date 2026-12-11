"""Free-fermion calibration of cfit (exact correlation-matrix entropies).

Usage: OMP_NUM_THREADS=1 python3 calib_ff.py [generic|hybrid|resolution|casimir|all]
Writes data/ff_<part>.json and prints the tables quoted in README.md.
"""
import json
import os
import sys
import time
import warnings

import numpy as np

import cfit as cf

HERE = os.path.dirname(os.path.abspath(__file__))
os.makedirs(os.path.join(HERE, "data"), exist_ok=True)

# generic Fermi seas with F = 1..6 Fermi pairs (velocities from poly_band_blocks)
KF = {
    1: [1.1],
    2: [0.7, 2.0],
    3: [0.5, 1.3, 2.2],
    4: [0.4, 1.0, 1.7, 2.5],
    5: [0.35, 0.9, 1.45, 2.05, 2.7],
    6: [0.3, 0.75, 1.2, 1.7, 2.2, 2.75],
}


def open_profile(blocks, L, dense_max=512):
    h = cf.ff_hopping_matrix(L, blocks, "open")
    C = cf.ff_ground_correlation(h)
    if L <= dense_max:
        x = np.arange(1, L)
    else:  # strided cuts, each with its neighbours (for the 'smooth' and parity methods)
        base = np.unique(np.linspace(2, L - 2, 48).astype(int))
        x = np.unique(np.array([base - 1, base, base + 1]))
    return x, cf.ff_profile(C, 1, x)


def ring_profile(kF, blocks, L, nx=64):
    E, eps = cf.ff_ring_energy(blocks, L)
    k = 2 * np.pi * np.arange(L) / L
    x = np.arange(1, L) if L <= 256 else np.unique(np.array(
        [b + d for b in np.linspace(2, L - 2, nx).astype(int) for d in (-1, 0, 1)]))
    return x, cf.ff_ring_block_entropies(k[eps < 0], L, x)


def part_generic():
    res = []
    for F, kF in KF.items():
        blocks, v = cf.poly_band_blocks(kF)
        prof = {}
        for L in (32, 64, 128, 256, 512, 1024):
            t = time.time()
            x, S = open_profile(blocks, L)
            prof[L] = (x, S)
            e = cf.c_open(S, L, x, osc_q=sorted(set(np.round(np.r_[2 * np.array(kF)], 6))) if False else "auto",
                          nfreq=min(2 * F, 6))
            row = dict(F=F, L=L, bc="open", c=e.value, stat=e.stat, sys=e.sys, vmin=float(v.min()),
                       vmax=float(v.max()))
            if L // 2 in prof:
                xh, Sh = prof[L // 2]
                xm = list(x).index(L // 2) if L // 2 in x else None
                xq = list(xh).index(L // 4) if L // 4 in xh else None
                if xm is not None and xq is not None:
                    row["c_dbl"] = cf.c_doubling(S[xm], Sh[xq])
                row["c_dbl_avg"] = cf.c_doubling_avg(S, x, L, Sh, xh)
            Lr = L + 1
            xr, Sr = ring_profile(kF, blocks, Lr)
            er = cf.c_ring(Sr, Lr, xr, nfreq=min(2 * F, 6))
            row.update(c_ring=er.value, stat_ring=er.stat, sys_ring=er.sys, time=time.time() - t)
            res.append(row)
            print(f"F={F} L={L:5d} open {e.value:.3f}+-{e.stat:.3f}+-{e.sys:.3f}  dbl {row.get('c_dbl', np.nan):.3f}"
                  f" dbl_avg {row.get('c_dbl_avg', np.nan):.3f}  ring {er.value:.3f}+-{er.stat:.3f}+-{er.sys:.3f}"
                  f"  ({row['time']:.1f}s)", flush=True)
    return res


def part_hybrid():
    """Two orbitals: A (t=1, kF=pi/2), B (t=r, kF~1.0), on-site hybridization V = 0.3 r.  c = 2 for all r;
    velocities differ by ~1/r.  Entropy (ring) vs Casimir amplitude vs tower velocities."""
    res = []
    for r in (1.0, 0.1, 0.01):
        muB = -2 * r * np.cos(1.0)
        T0 = np.array([[0.0, 0.3 * r], [0.3 * r, muB]])
        T1 = np.diag([-1.0, -r])
        blocks = {0: T0, 1: T1}
        for L in (34, 66, 130, 258, 514):
            h = cf.ff_hopping_matrix(L, blocks, "periodic")
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                C, E0 = cf.ff_ground_correlation(h, return_energy=True)
            x = np.arange(1, L) if L <= 130 else np.unique(np.array(
                [b + d for b in np.linspace(2, L - 2, 48).astype(int) for d in (-1, 0, 1)]))
            S = cf.ff_profile(C, 2, x)
            er = cf.c_ring(S, L, x, nfreq=4)
            # single-particle bands and velocities at the Fermi points
            k = 2 * np.pi * np.arange(L) / L
            eps = np.array([np.linalg.eigvalsh(T0 + T1 * 2 * np.cos(kk)) for kk in k])
            res.append(dict(r=r, L=L, c_ring=er.value, stat=er.stat, sys=er.sys, E0=E0))
            print(f"hybrid r={r} L={L} ring c={er.value:.3f}+-{er.stat:.3f}+-{er.sys:.3f} E0={E0:.8f}", flush=True)
        # exact Fermi velocities from the infinite-L dispersion
        kk = np.linspace(1e-4, np.pi, 200001)
        vs = []
        for band in range(2):
            e = np.array([np.linalg.eigvalsh(T0 + T1 * 2 * np.cos(q))[band] for q in kk[::50]])
            q = kk[::50]
            i = np.nonzero(np.diff(np.sign(e)))[0]
            vs += [float(abs((e[j + 1] - e[j]) / (q[j + 1] - q[j]))) for j in i]
        res.append(dict(r=r, velocities=vs))
        print("  velocities", vs, flush=True)
    return res


def part_casimir():
    """Casimir amplitude on rings vs sum of velocities; tower velocities."""
    res = []
    # (1) XX at half filling, closed shells L = 2 mod 4, PBC: A = v = 2 exactly in the limit
    for F, kF, Ls in [(1, [np.pi / 2], np.arange(18, 515, 16)),
                      (2, KF[2], np.arange(40, 1025, 8)),
                      (3, KF[3], np.arange(40, 1025, 8))]:
        blocks, v = cf.poly_band_blocks(kF)
        E = [cf.ff_ring_energy(blocks, int(L))[0] for L in Ls]
        A = cf.casimir_fit(Ls, E, "periodic", fit_const=True)
        # tower: lowest particle-hole excitations at momentum 2 pi / L near each Fermi point
        L = int(Ls[-1])
        _, eps = cf.ff_ring_energy(blocks, L)
        occ = eps < 0
        exc = []
        for n in range(L):
            m = (n + 1) % L
            if occ[n] and not occ[m]:
                exc.append(eps[m] - eps[n])
            if occ[m] and not occ[n]:
                exc.append(eps[n] - eps[m])
        tw = cf.tower_velocities(L, np.array(exc), 0.0)
        res.append(dict(F=F, A=A.value, A_stat=A.stat, A_sys=A.sys, sum_v=float(v.sum()), v=list(v),
                        tower=tw))
        print(f"Casimir F={F}: A = {A.value:.4f}+-{A.stat:.4f}+-{A.sys:.4f}; sum v = {v.sum():.4f}; "
              f"c if v_max assumed = {A.value / v.max():.3f}; tower {tw}", flush=True)
    return res


def ceff_curve(intervals, ells):
    """c_eff(ell) = 3 [S(2 ell) - S(ell)] / log 2 with S averaged over 4 consecutive block lengths."""
    out = []
    for ell in ells:
        s1 = np.mean([cf.ff_infinite_block(intervals, ell + j) for j in range(4)])
        s2 = np.mean([cf.ff_infinite_block(intervals, 2 * ell + 2 * j) for j in range(4)])
        out.append(3 * (s2 - s1) / np.log(2))
    return np.array(out)


def part_resolution():
    """Crossover of the infinite-chain block c_eff(ell) for Fermi seas with one small k-space feature of
    size delta (close pair of Fermi points / small pocket / narrow hole).  True c = 3, short-scale c = 2."""
    res = []
    seas = {
        "narrow_pocket": lambda d: [(-0.6, 0.6), (1.5, 1.5 + d), (-1.5 - d, -1.5)],
        "narrow_hole": lambda d: [(-1.5, -1.0 - d), (-1.0, 1.0), (1.0 + d, 1.5), ],
        "k0_pocket": lambda d: [(-d / 2, d / 2), (1.2, 2.2), (-2.2, -1.2)],
    }
    for name, sea in seas.items():
        for d in (0.3, 0.1, 0.03, 0.01):
            lmax = int(min(2048, 25 / d))
            ells = np.unique(np.geomspace(2, lmax, 14).astype(int))
            t = time.time()
            ce = ceff_curve(sea(d), ells)
            res.append(dict(sea=name, delta=d, ell=ells.tolist(), ceff=ce.tolist()))
            print(name, d, " ".join(f"{l * d:.2g}:{c:.2f}" for l, c in zip(ells, ce)), f"({time.time() - t:.0f}s)",
                  flush=True)
    return res


def part_polyopen():
    """Finite open chains and rings of the narrow-pocket model: c fits versus L delta."""
    res = []
    for d in (0.3, 0.1, 0.03):
        blocks, v = cf.poly_band_blocks([0.6, 1.5, 1.5 + d])
        for L in (32, 64, 128, 256, 512, 1024):
            x, S = open_profile(blocks, L, dense_max=256)
            e = cf.c_open(S, L, x, nfreq=6)
            xr, Sr = ring_profile(None, blocks, L + 1)
            er = cf.c_ring(Sr, L + 1, xr, nfreq=6)
            res.append(dict(sea="poly_open", delta=d, L=L, c=e.value, stat=e.stat, sys=e.sys,
                            c_ring=er.value, stat_ring=er.stat, sys_ring=er.sys, vratio=float(v.max() / v.min())))
            print(f"poly delta={d} L={L} L*delta={L * d:.3g} open c={e.value:.3f}+-{e.stat:.3f}+-{e.sys:.3f}"
                  f"  ring c={er.value:.3f}+-{er.stat:.3f}+-{er.sys:.3f}  vmax/vmin={v.max() / v.min():.0f}", flush=True)
    return res


if __name__ == "__main__":
    parts = sys.argv[1:] or ["all"]
    if parts == ["all"]:
        parts = ["casimir", "hybrid", "generic", "resolution"]
    for p in parts:
        r = globals()["part_" + p]()
        with open(os.path.join(HERE, "data", f"ff_{p}.json"), "w") as f:
            json.dump(r, f, default=float)
