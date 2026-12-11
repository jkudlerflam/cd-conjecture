"""Adversary: rerun the unlocked seed (phi=0.3, chi 32->64) continued at phi_target, chi=96,128, and evaluate E per site
explicitly from <c+_x c_x+1>, <c+_x c_x+2>, <n_x n_x+1> (expectation_value_term), to check the dmrg energy estimate.
usage: python3 toy_seed_check.py phi_target V out.json"""
import sys, json, numpy as np
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg
sys.argv = [sys.argv[0], "0.3", sys.argv[1], sys.argv[2], sys.argv[3]]
src = open(__file__.replace("toy_seed_check.py", "toy_seed_adv.py")).read().split("res = {}")[0]
exec(src)
def Eexp(psi, phi, V):
    tot = 0
    for x in range(8):
        h1 = psi.expectation_value_term([("Cd", x), ("C", x + 1)])
        h2 = psi.expectation_value_term([("Cd", x), ("C", x + 2)])
        nn = psi.expectation_value_term([("N", x), ("N", x + 1)])
        tot += -2 * np.real(h1) + 2 * np.real(np.exp(-1j * phi) * h2) + V * np.real(nn)
    return tot / 8, float(np.mean(psi.expectation_value("N")))
Ms, Mt = Toy({"phi": ps, "V": V}), Toy({"phi": pt, "V": V})
psi = MPS.from_product_state(Mt.lat.mps_sites(), [1, 0, 0, 0, 1, 0, 0, 0], bc="infinite", dtype=complex)
r = [run(psi, Ms, 32, True), run(psi, Ms, 64, False)]
for chi in [96, 128]:
    d = run(psi, Mt, chi, False); d["E_explicit"], d["density"] = Eexp(psi, pt, V); r.append(d); print(d, flush=True)
json.dump(dict(phi_seed=ps, phi_target=pt, V=V, res=r), open(out, "w"), indent=1)
