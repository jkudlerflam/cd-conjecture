"""[numerical] Static orbital-0 density susceptibility chi00(q) of the free n=2 COEFFICIENT band model
(Lindhard, both bands, mu=0), and the induced orbital-1 density-density interaction obtained by
integrating out orbital-0 fluctuations at second order in the giant right-cell coupling c n_R0 n_R1
(c = -914065.16 per t^2, band units):

    H_ind = (1/2) sum_{x,y} V_ind(x-y) n_{x,1} n_{y,1},   V_ind(q) = -c^2 chi00(q) t^4      [heuristic RG]

(standard second-order result: E2 = -(1/2) sum g^2 phi phi chi with chi the Lindhard response; the
audit sweep6 script induced.py used -(c^2/2) chi00, i.e. half of this; see README).
Also writes V_ind(r) for |r| <= 400 cells. Writes chi00.json (~5 s)."""
import json, time
import numpy as np
from common import M, TWOPI, G_PAR, HERE

t0 = time.time()
NK = 2 ** 18
MQ = 1024
ks = TWOPI * (np.arange(NK) + 0.5) / NK - np.pi
E, Q = np.linalg.eigh(M.h_free(ks))
f = (E < 0).astype(float)
w0 = Q[:, 0, :]  # orbital-0 amplitude of band m at k
step = NK // MQ
chi = np.zeros(MQ)
chi_lowonly = np.zeros(MQ)  # contribution with both states within 1e-3 of mu (narrow-band intraband, the RG's own modes)
for m in range(MQ):
    s = 0.0
    sl = 0.0
    E2 = np.roll(E, -m * step, axis=0)
    f2 = np.roll(f, -m * step, axis=0)
    w2 = np.roll(w0, -m * step, axis=0)
    for a in range(2):
        for b in range(2):
            num = f[:, a] - f2[:, b]
            nz = num != 0
            ov = np.abs(np.conj(w0[nz, a]) * w2[nz, b]) ** 2
            den = E2[nz, b] - E[nz, a]
            term = num[nz] * ov / den
            s += term.sum()
            low = (np.abs(E2[nz, b]) < 1e-3) & (np.abs(E[nz, a]) < 1e-3)
            sl += term[low].sum()
    chi[m] = s / NK
    chi_lowonly[m] = sl / NK
qs = TWOPI * np.arange(MQ) / MQ
Vq = -(G_PAR ** 2) * chi  # per t^4
R = 400
r = np.arange(-R, R + 1)
Vr = np.array([np.mean(Vq * np.cos(qs * rr)) for rr in r])
out = dict(status="[numerical] Lindhard chi00, NK=2^18, MQ=1024, mu=0, free COEFFICIENT n=2 band model",
           c_per_t2=G_PAR, q=qs.tolist(), chi00=chi.tolist(), chi00_low_energy_part=chi_lowonly.tolist(),
           Vind_q_per_t4=Vq.tolist(), r=r.tolist(), Vind_r_per_t4=Vr.tolist(),
           chi00_max=float(chi.max()), q_at_max=float(qs[chi.argmax()]), chi00_q0=float(chi[0]),
           chi00_low_max=float(np.abs(chi_lowonly).max()),
           Vind_r0_per_t4=float(Vr[R]), decay_length_cells=None, runtime_s=time.time() - t0)
# decay length of |V(r)| envelope
env = np.abs(Vr[R:])
idx = np.where(env < env[0] * np.exp(-1))[0]
out["decay_length_cells"] = int(idx[0]) if len(idx) else None
json.dump(out, open(HERE / "chi00.json", "w"), indent=0)
print({k: out[k] for k in ("chi00_max", "q_at_max", "chi00_q0", "chi00_low_max", "Vind_r0_per_t4", "decay_length_cells", "runtime_s")})
for rr in (0, 1, 2, 5, 10, 30, 100, 200, 400):
    print(rr, Vr[R + rr])
