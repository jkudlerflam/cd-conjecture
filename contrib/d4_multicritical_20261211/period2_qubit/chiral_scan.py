"""mu-window (in units of the effective bandwidth) where the free second-order SW model has c_free = 2 (8 BdG zeros),
for period-2 points with D != 0 and a gauge-invariant hop flux theta = arg(d_o d_e).  python chiral_scan.py (~3 min)"""
import numpy as np, sw2, bdg_scan
bdg_scan.Ks = np.linspace(-np.pi, np.pi, 1201)[:-1]
dl = 3 / 16
rows = [("uniform real (candidate line)", dict(d=(dl, dl), p=(1.0, -1.0), J=(1., 1.))),
        ("period-2 real, p_e=-0.8", dict(d=(dl, dl), p=(1.0, -0.8), J=(1., 1.)))]
for th in (0.3, 0.6, 1.0):
    rows.append(("period-2 chiral theta=%.1f, p_e=-0.8" % th, dict(d=(dl, dl * np.exp(1j * th)), p=(1.0, -0.8), J=(1., 1.))))
    rows.append(("uniform-ratio chiral theta=%.1f, p_e=-1" % th, dict(d=(dl, dl * np.exp(1j * th)), p=(1.0, -1.0), J=(1., 1.))))
for name, par in rows:
    co = sw2.bulk(8, par)
    ev = np.array([np.linalg.eigvalsh(sw2.hm(co, 0.0, K)) for K in bdg_scan.Ks])
    lo, hi = ev.min(), ev.max()
    mus = np.linspace(lo, lo + 0.6 * (hi - lo), 31)
    cs = []
    for mu in mus:
        g, nz = bdg_scan.bdg_gapless(co, mu); cs.append(nz / 4)
    cs = np.array(cs)
    print("%-42s |D_AA|=%.4f  c_free over lower 60%% of band: %s  frac(c=2)=%.2f" % (
        name, abs(co["D_AA"]), "".join(str(int(round(2 * c))) for c in cs), np.mean(np.isclose(cs, 2))), flush=True)
