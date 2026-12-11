"""c_free windows on the D=0 surface |d_e/d_o| = |p_e/p_o| = r (real couplings, rot frame), versus r. ~2 min"""
import numpy as np, sw2, bdg_scan
bdg_scan.Ks = np.linspace(-np.pi, np.pi, 1201)[:-1]
dl = 3 / 16
for r in (1.0, 0.8, 0.6, 0.4):
    par = dict(d=(dl, r * dl), p=(1.0, -r), J=(1., 1.))
    co = sw2.bulk(8, par)
    ev = np.array([np.linalg.eigvalsh(sw2.hm(co, 0.0, K)) for K in bdg_scan.Ks]); lo, hi = ev.min(), ev.max()
    mus = np.linspace(lo, lo + 0.6 * (hi - lo), 31); cs = np.array([bdg_scan.bdg_gapless(co, m)[1] / 4 for m in mus])
    print("r=%.1f |D|=%.1e tAA=%.4f eA=%.4f c_free(2c): %s frac(c=2)=%.2f" % (r, abs(co["D_AA"]), co["t_AA"].real, co["eA"],
          "".join(str(int(round(2 * c))) for c in cs), np.mean(np.isclose(cs, 2))), flush=True)
