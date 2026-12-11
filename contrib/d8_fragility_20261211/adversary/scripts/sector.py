"""One particle-number sector of proxy/fin.py (same model, same start, same DMRG params), so that the five
sectors of one (F, VAR, V, L, CHI) point can run as separate 1-core jobs.
Usage: python3 sector.py F VAR V L CHI DN   -> ../data/sec_F{F}_{VAR}_V{V}_L{L}_chi{CHI}_dn{DN}.json"""
import sys, os, json, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "proxy"))
import warnings; warnings.filterwarnings("ignore")
from fin import M, free_levels, free_S_mid
from idmrg import band as _band_cached
import pts


def band(F, var):
    """proxy/idmrg.band without writing proxy/data/bands.json (read the cache if the key exists)."""
    cache = os.path.join(HERE, "..", "..", "proxy", "data", "bands.json")
    db = json.load(open(cache)) if os.path.exists(cache) else {}
    if f"{F}_{var}" in db:
        return _band_cached(F, var)
    tt, p, nu, v = pts.info(F, var)
    return tt, dict(nu=nu, p=list(map(float, p)), v=v)
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg

F, var, V, L, chi, dn = int(sys.argv[1]), sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
tt, d = band(F, var)
N0 = int(round(d["nu"]*L)) if F != 3 else L//2
e = free_levels(tt, L)
n = N0 + dn
occ = np.zeros(L, int)
if F % 2 == 0:
    ne, no = (n+1)//2, n//2
    ev, od = np.arange(0, L, 2), np.arange(1, L, 2)
    occ[ev[np.round(np.linspace(0, len(ev)-1, ne)).astype(int)]] = 1
    if no:
        occ[od[np.round(np.linspace(0, len(od)-1, no)).astype(int)]] = 1
else:
    occ[np.round(np.linspace(0, L-1, n)).astype(int)] = 1
model = M(dict(L=L, tt=tt, V=V))
psi = MPS.from_product_state(model.lat.mps_sites(), ["full" if o else "empty" for o in occ], bc="finite")
params = dict(mixer=True, max_E_err=1e-11, max_S_err=1e-7, min_sweeps=6, max_sweeps=30,
              chi_list={0: 32, 3: chi//2, 6: chi}, max_trunc_err=1.0, trunc_params=dict(chi_max=chi, svd_min=1e-11))
t0 = time.time()
info = dmrg.run(psi, model, params)
dens = [float(x) for x in psi.expectation_value("N")]
out = dict(F=F, var=var, V=V, L=L, chi=chi, dn=dn, N0=N0, E=float(info["E"]), E_free=float(np.sum(e[:n])),
           trunc=float(info["sweep_statistics"]["max_trunc_err"][-1]), S=[float(s) for s in psi.entanglement_entropy()],
           S_free_mid=free_S_mid(tt, L, n), dens=dens, sec=time.time()-t0)
json.dump(out, open(os.path.join(HERE, "..", "data", f"sec_F{F}_{var}_V{V:g}_L{L}_chi{chi}_dn{dn}.json"), "w"))
print(json.dumps({k: out[k] for k in ("F", "var", "V", "L", "chi", "dn", "E", "E_free", "trunc", "sec")}), flush=True)
