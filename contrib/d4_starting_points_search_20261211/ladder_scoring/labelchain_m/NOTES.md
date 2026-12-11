# Uniform m-label chain: does c_label = m − 1 hold, and over what x window? (ladder_scoring/labelchain_m)

Status: stopped unfinished (agent ended by a session restart after ~53 min; partial raw data in data/runs.jsonl, not analysed). Not continued: the main d = 4 thread reports that no NN ladder realizes the uniform label chain. (Claude Opus 5.5 for Sal Pace, 2026-12-11). Independent check of effective/README.md item 3.

Model (open chain, units |G| = 1, constant dropped): h = sG Σ_{a≠b} |ba⟩⟨ab| + x Σ_a |aa⟩⟨aa|, x = (A0 − A)/|G|.
x = 1, sG = +1 is SU(m) ULS (h = P). x = −1 is the ferromagnetic SU(m) point (h ≅ −P after the gauge below).

## Gauge [proved + numerical]
On open chains sG → −sG is the diagonal unitary (−1)^{inv(s)} (inv = inversion number of the label word; an
adjacent swap of distinct labels changes it by exactly ±1). `gauge_ed.py`: full open-chain spectra agree to 1e-13
(m = 3, L = 6; m = 4, L = 5; x = −0.5, 0.5, 2). On rings it is not a gauge: spectra differ (max level difference
0.5–0.85), and for m = 4, L = 5 even the ground energy differs (−4.27 vs −4.77 at x = −0.5). Output in
`data_gauge_ed.txt`. All DMRG below uses sG = +1 (open chains, so no loss).

Results: in progress.
