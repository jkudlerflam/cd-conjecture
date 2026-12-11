"""[heuristic RG + mean field] One-loop criterion with self-consistent Hartree-Fock Fermi data:
for each phi and V, Fermi points / velocities from hf.py, vertex V n_x n_{x+1} projected with fragility, flow with
near-resonant vertices switched off at ln(Lambda/q_HF). Reports the critical V (largest |V| that stays weak) for
V < 0 (and V > 0 where HF keeps 4 Fermi points). Writes data/hf_oneloop.json."""
import sys, json
import numpy as np
sys.path.insert(0, "/home/user/cd-conjecture/contrib/d8_fragility_20261211/rg")
from fragility import FermiSet
from band import eps, deps, mismatch
from hf import hf

def hf_fermiset(phi, V, Lambda=None):
    ks, s, c = hf(phi, V)
    if len(ks) != 4:
        return None, None
    v = deps(ks, phi) - 2 * V * (-np.sin(ks) * c + np.cos(ks) * s)
    return FermiSet(ks, v, Lambda=Lambda), ks

def strong(phi, V, Lambda=None):
    fs, ks = hf_fermiset(phi, V, Lambda)
    if fs is None:
        return None
    G = fs.gamma_from_twobody([(V, (0, 0), (1, 0), (1, 0), (0, 0))])
    return fs.flow(G, 40.0, threshold=1.0)["reason"] == "strong"

out = []
for Lam in (None, 0.1):
    for phi in (0.0, 0.05, 0.1, 0.2, 0.3, 0.45):
        Vs = -np.arange(0.5, 3.01, 0.05)
        Vc = None
        for V in Vs:
            if strong(phi, V, Lam):
                Vc = float(V); break
        fs, ks = hf_fermiset(phi, -1.5, Lam)
        r = dict(Lambda=fs.Lambda, phi=phi, qHF_at_V_m1p5=abs(mismatch(ks)), Vc_neg_first_strong=Vc)
        out.append(r); print(r, flush=True)
json.dump(out, open("data/hf_oneloop.json", "w"), indent=1)
