"""Order-of-magnitude bookkeeping for the n=2 COEFFICIENT member. Writes constants.json (seconds).

(1) Corollary E rate conditions as written (construction/README.md §6): d = 8^(n+3), x = log4+2+3eta,
    kappa_* = 4 log d + log 12 + 3, eta = 1/128.  [arithmetic on the written constants; the bound
    ||A_X|| <= 10 on the 2-cell wall-pair source term of Y_1 = lambda A is a crude operator-norm bound,
    ||c_j|| <= 2 so ||2I + [c,c^dag]|| <= 10]  -> t_1 as written.
(2) Thresholds for an uncomputed payload-dependent code-diagonal coefficient c_p t^p (absolute units
    lambda^2 g^2 = t^12 bond units, like |T00|) to stay below (a) 0.1 x the dimensionless RG scale
    2 pi v_F and (b) Delta_ps/4 as a one-body Fermi-point shift (worst case, fully TR-odd).  [arithmetic]
(3) chi as a second physical control: dDelta_ps/dchi of the free band (finite difference).  [numerical]
"""
import json
import numpy as np
from common import M, HERE, filling, wrap

n = 2
d = 8 ** (n + 3)
eta = 1 / 128
x = np.log(4) + 2 + 3 * eta
kappa_star = 4 * np.log(d) + np.log(12) + 3
absT00 = 5.487003368083006e-20
vF = 1.77e-4
Dps = 1.92091e-4
out = dict(n=n, d=d, x=x, kappa_star=kappa_star, kappa_star_over_n_plus_3=kappa_star / (n + 3))

# (1) deep-anchor condition for Y_1 = lambda A, |X| = 2 cells, ||A_X|| <= 10:
#     sum rho e^{x|X|} <= ||Y_1||_kappa <= e^{2 kappa} * 10 * lambda  must be <= eta * Delta_deep = eta/2
A = 10.0
lam_max = (eta / 2) / (A * np.exp(2 * kappa_star))
out["Y1_kappa_norm_per_lambda"] = A * np.exp(2 * kappa_star)
out["lambda_max_R1_deep"] = lam_max
out["t1_as_written_R1_deep"] = lam_max ** 0.2
# direct matrix-unit count instead of kappa_*: rho e^{x|X|} = (3 d^4 e^x)^2 ||block||
direct = (3 * d ** 4 * np.exp(x)) ** 2 * A
out["t1_direct_count"] = ((eta / 2) / direct) ** 0.2
# pin anchor: Ytilde ~ C lambda^2 on 2 cells must be <= eta*lambda  -> lambda <= eta/(C e^{2kappa}), C ~ 1
out["t1_as_written_R1_pin_C1"] = (eta / np.exp(2 * kappa_star)) ** 0.2
# per-step gain of the Lemma A iteration ~ ||Y_1||_kappa-type constant x lambda
out["LemmaA_gain_per_step_at_t"] = {str(t): float(A * np.exp(2 * kappa_star) * t ** 5) for t in (1e-9, 1e-8, 1e-5, 8e-5)}
# n-dependence of t_1 (same crude A): t_1 ~ (eta/(2 A e^{2 kappa_*(n)}))^{1/5}
out["t1_as_written_vs_n"] = {str(m): float(((eta / 2) / (A * np.exp(2 * (4 * np.log(8 ** (m + 3)) + np.log(12) + 3)))) ** 0.2)
                             for m in (2, 3, 5, 6, 10, 11)}

# (2) thresholds for c_p t^p (absolute) -> band units c_p t^(p-12)/|T00|
thr = {}
for p in (15, 16, 17):
    for cp in (1e-6, 1e-10, 1e-14, 1e-18):
        # (a) interaction: c t^(p-12)/|T00| < 0.1 * 2 pi vF ;  (b) one-body shift: c t^(p-12)/|T00| / vF < Dps/4
        ta = (0.1 * 2 * np.pi * vF * absT00 / cp) ** (1 / (p - 12))
        tb = (Dps / 4 * vF * absT00 / cp) ** (1 / (p - 12))
        thr["p%d_c%.0e" % (p, cp)] = dict(t_max_interaction=float(min(ta, 1)), t_max_onebody_shift=float(min(tb, 1)))
out["uncomputed_coefficient_thresholds"] = thr
out["known_t14_parity_coefficient_absolute"] = 4.570e5 * absT00
out["known_t16_parity_coefficient_absolute"] = 177 * absT00

# (3) chi as a control
def dps_at(chi):
    h = lambda k: M.h_free(k, chi=chi)
    f, pts = filling(h)
    k = [p["k"] for p in pts]
    return abs(float(wrap(k[0] + k[3] - k[1] - k[2]))), f
c0 = M.CHI
D0, f0 = dps_at(c0)
D1, f1 = dps_at(c0 * 1.01)
out["chi_control"] = dict(chi=c0, Delta_ps=D0, dlnDps_dlnchi=float((np.log(D1) - np.log(D0)) / np.log(1.01)),
                          dfilling_dlnchi=float((f1 - f0) / np.log(1.01)))
json.dump(out, open(HERE / "constants.json", "w"), indent=1)
print(json.dumps(out, indent=1))
