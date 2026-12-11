"""Validation of fragility.py on known cases. Writes validate.json."""
import sys; sys.path.insert(0,"/home/user/cd-conjecture/contrib/d8_fragility_20261211/rg")
import json, sys
from pathlib import Path
import sys; sys.path.insert(0,"/home/user/cd-conjecture/contrib/d8_fragility_20261211/rg")
import numpy as np
from fragility import FermiSet, wrap

out = {}
rng = np.random.default_rng(1)

# 1. spinless single channel: Dzyaloshinskii-Larkin, no flow for any forward g (unequal velocities too)
fs = FermiSet([0.7, -0.7], [1.3, -0.4], Lambda=1e-9)
G = np.zeros((2,) * 4, complex)
g = 0.37
for a, b in [(0, 1), (1, 0)]:
    G[a, b, a, b] = g; G[a, b, b, a] = -g
b = fs.beta(G, fs.mask_at(0))
out["spinless_DL_max_beta"] = float(np.abs(b).max())

# 1b. spinless two channels (Le Hur-Rice / d7 two-channel reduction): D^2 - 2(1+rho)P^2 conserved
fs2 = FermiSet([0.5, 1.4, -0.5, -1.4], [1.0, 2.0, -1.0, -2.0], Lambda=1e-9)
# points 0=R1,1=R2,2=L1,3=L2 ; densities f_ij (R_i L_j), pair c (R1 L1 <-> R2 L2)
f = np.array([[0.30, 0.10], [0.10, 0.25]]); c = 0.2
G = np.zeros((4,) * 4, complex)
def put(a, b, cc, d, val):
    for (A, B, s1) in ((a, b, 1), (b, a, -1)):
        for (C, D, s2) in ((cc, d, 1), (d, cc, -1)):
            G[A, B, C, D] += s1 * s2 * val
R = [0, 1]; L = [2, 3]
for i in range(2):
    for j in range(2):
        put(R[i], L[j], R[i], L[j], f[i, j])
put(R[0], L[0], R[1], L[1], c); put(R[1], L[1], R[0], L[0], c)
v = np.array([1.0, 2.0])
def DP(G):
    F = lambda i, j: G[R[i], L[j], R[i], L[j]].real / (np.pi * (v[i] + v[j]))
    D = F(0, 0) + F(1, 1) - 2 * F(0, 1)
    P = G[R[0], L[0], R[1], L[1]].real / (2 * np.pi * np.sqrt(v[0] * v[1]))
    return D, P
rho = 4 * v[0] * v[1] / (v[0] + v[1]) ** 2
D0, P0 = DP(G)
r = fs2.flow(G, 3.0, threshold=50)
D1, P1 = DP(r["G"])
out["two_channel"] = dict(D0=D0, P0=P0, D_end=D1, P_end=P1, l_end=r["l_end"],
                          invariant0=D0 ** 2 - 2 * (1 + rho) * P0 ** 2, invariant_end=D1 ** 2 - 2 * (1 + rho) * P1 ** 2)
# numerical derivative check vs dP/dl = -D P, dD/dl = -2(1+rho)P^2
bt = fs2.beta(G, fs2.mask_at(0))
eps = 1e-7
Dp, Pp = DP(G + eps * bt)
out["two_channel_rates"] = dict(dP_num=(Pp - P0) / eps, dP_pred=-D0 * P0, dD_num=(Dp - D0) / eps, dD_pred=-2 * (1 + rho) * P0 ** 2)

# 2. spinful Hubbard chain, kF != pi/2: points 0=R up,1=R dn,2=L up,3=L dn ; orbitals = spin
def hubbard(kF, U, lmax, thr=10.0):
    vF = 2 * np.sin(kF)
    u = np.array([[1, 0], [0, 1], [1, 0], [0, 1]], complex)
    fs = FermiSet([kF, kF, -kF, -kF], [vF, vF, -vF, -vF], u=u, Lambda=1e-9)
    G = fs.gamma_from_twobody([(U, (0, 0), (0, 1), (0, 1), (0, 0))])
    r = fs.flow(G, lmax, threshold=thr, record=0.05)
    g1 = r["G"][0, 3, 2, 1].real  # psi^dag_{R up} psi^dag_{L dn} psi_{R dn} psi_{L up}
    g2 = r["G"][0, 3, 0, 3].real
    g1_pred = U / (1 + U * r["l_end"] / (np.pi * vF))
    return dict(kF=kF, U=U, l_end=r["l_end"], reason=r["reason"], g1=g1, g1_pred=g1_pred,
                g2_minus_g1_over_2=g2 - g1 / 2, bare_g2_minus_g1_over_2=U / 2,
                l_pole_pred=np.pi * vF / abs(U) if U < 0 else None)
out["hubbard_repulsive"] = hubbard(1.0, 0.5, 20.0)
out["hubbard_attractive"] = hubbard(1.0, -0.5, 40.0, thr=5.0)

# 2b. half filling: umklapp g3 = U, charge gap for U>0: g3 grows, dg3/dl = -g3(2g2-g1)/(pi v)
def halffill(U, lmax):
    vF = 2.0
    u = np.array([[1, 0], [0, 1], [1, 0], [0, 1]], complex)
    fs = FermiSet([np.pi / 2] * 2 + [-np.pi / 2] * 2, [vF, vF, -vF, -vF], u=u, Lambda=1e-9)
    G = fs.gamma_from_twobody([(U, (0, 0), (0, 1), (0, 1), (0, 0))])
    g3_0 = G[0, 1, 2, 3].real  # R up R dn <- L up L dn
    bt = fs.beta(G, fs.mask_at(0))
    r = fs.flow(G, lmax, threshold=5.0)
    return dict(U=U, g3_0=g3_0, dg3_num=bt[0, 1, 2, 3].real, dg3_pred=+g3_0 * (2 * U - U) / (np.pi * vF),
                l_end=r["l_end"], reason=r["reason"])
out["hubbard_half_filling_U+0.5"] = halffill(0.5, 60.0)

# 3. d7 cooper flow reproduction (pole s* = 0.6201768...)
d7 = json.load(open(Path("/home/user/cd-conjecture/contrib") / "d7_cooper_flow_20261207/vertices/forward.json"))
F_RL, C_RL, F_RR = np.array(d7["F_RL"]), np.array(d7["C_RL"]), np.array(d7["F_RR"])
vv = np.array(d7["v"]); n = len(vv)
kpos = np.array([ch["k_positive"] for ch in d7["channels"]])
sgn = np.array(d7["right_sign"])
K = sgn * kpos  # right mover momenta
fs7 = FermiSet(np.r_[K, -K], np.r_[vv, -vv], Lambda=1e-12)
G = np.zeros((2 * n,) * 4, complex)
def put7(a, b, cc, d, val):
    for (A, B, s1) in ((a, b, 1), (b, a, -1)):
        for (C, D, s2) in ((cc, d, 1), (d, cc, -1)):
            G[A, B, C, D] += s1 * s2 * val
SC = 1e-11  # g^2 so that s = 1e11 g^2 l = l
for i in range(n):
    for j in range(n):
        put7(i, n + j, i, n + j, SC * F_RL[i, j])
        if i != j:
            put7(i, n + i, j, n + j, SC * C_RL[i, j])
        if i < j:
            put7(i, j, i, j, SC * F_RR[i, j]); put7(n + i, n + j, n + i, n + j, SC * F_RR[i, j])
# check resonance structure: only densities and the 5 zero-momentum pairs
r = fs7.flow(G, 2.0, threshold=1e7)
out["d7_pole"] = dict(l_end=r["l_end"], reason=r["reason"], target="0.6201768517 < s* < 0.6201768576",
                      dominant=[int(x) for x in np.unravel_index(np.argmax(np.abs(r["G"])), r["G"].shape)])
json.dump(out, open("/tmp/audit/sweep6/a/validate_out.json","w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
