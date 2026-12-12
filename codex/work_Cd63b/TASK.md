# A reasonable doubling constant for XXZ on −1/√2 ≤ J_z/J ≤ 0 (Cd63b)

You are working alone on one research question. Read only the files in this directory and write only inside it. Do not run network commands. There is no time limit. Work until you have a proof or a precise account of where each route you tried stops.

## Setting

The U(1) qubit chain on a ring of L sites, bond

    h = J_perp (S^x S^x + S^y S^y) + D (S^x S^y - S^y S^x) + J_z S^z S^z - (B/2)(S^z (x) 1 + 1 (x) S^z),

spin-1/2 operators, every real J_perp, D, J_z, B, periodic boundary conditions. Put J = sqrt(J_perp^2 + D^2) > 0 and Delta = J_z/J. The DM term is a hopping phase and is removed on the ring by a twisted boundary condition. M is the gauge-optimized half-spread of the bond,

    M = min over alpha, o of (lambda_max(h') - lambda_min(h'))/2,   h' = h + alpha 1 + o (x) 1 - 1 (x) o,

and E_L is the ring ground energy. The quantity to bound is

    Q_L = L (E_{2L} - 2 E_L)/M,

uniformly in L >= 2, the field B, the DM angle and the sign of J_perp, on the range −1/√2 ≤ Delta ≤ 0, that is Delta = −cos eta with pi/4 ≤ eta ≤ pi/2.

## Where things stand

The known bounds on sup Q_L, row by row (details in `_REPORT_bound_rounds.md`, §9.207 and §9.210):

- Delta ≤ −1: 0.
- −1 < Delta ≤ −1/√2: 2 pi sin(eta) + pi^2/4 ≤ 6.91 (Cd62, `_Cd62_PROOF.md`). Core: at zero field, L|F_{2L}(2n) − 2F_L(n)| ≤ pi J sin(eta) in every magnetization sector, by splitting each Bethe quantum number into two and bounding the total variation of an alternating sum of dressed velocities by 4 pi J sin(eta). That needs a kernel inequality, (6) in that file, for the finite Gaudin equation, which holds up to eta = pi/4 and fails beyond.
- −1/√2 ≤ Delta ≤ 0: about 1.7·10^20 (C136 at delta = 1 − 1/√2), a finiteness result with an absurd constant. This is the row to fix.
- 0 ≤ Delta ≤ 1: 4078. Delta > 1: 10781.

Also relevant: C200 (`_C200_PROOF.md`) closes −1 < Delta ≤ −cos(1/64) with a universal but non-explicit constant through a counting bound |N_x − N_0| ≤ K/L on the ground-state Bethe roots at every filling, proved by a discrete maximum principle; Remark 4.15 there extends it to Delta ≤ −1/√2. At Delta = 0 (XX) the chain is free fermions and the sharp constant is known (A ≤ 2M). On the zero-field line the sharp infrared value is known exactly (§9.69, Q = sin(gamma)/gamma). Numerically, exact diagonalization over random U(1) bonds has never found Q_L above about 0.1 of 6.91 on the strip; the true constant on the middle row is presumably of order one.

## Target

Prove sup Q_L ≤ K on −1/√2 ≤ Delta ≤ 0 with an explicit K of order 10 to 10^3, uniformly in L >= 2, B, the DM angle and the sign of J_perp. Any explicit K below 10^6 is a success. A bound on a sub-range (for example −1/√2 ≤ Delta ≤ −cos(eta_1) for some explicit eta_1 > pi/4, or a neighbourhood of Delta = 0) is a partial result worth reporting if the constant is explicit and reasonable.

Possible routes (not binding):

- Repair the Cd62 route past eta = pi/4: find a weaker kernel inequality that suffices, a different interpolation between the two L-rings and the 2L-ring (for example splitting quantum numbers in a different order, or interpolating in the twist), or a resolvent bound for the finite Gaudin matrix that holds on the whole range.
- Run C200's counting argument on the whole range −1 < Delta ≤ 0 while tracking every constant (Harnack constants, A, M, k).
- Interpolate from the free-fermion point Delta = 0, where everything is explicit, using the fact that the ground state in each sector is Perron–Frobenius and that Bethe roots move monotonically in Delta.
- Note that the field cancels between the two rings and the DM twist costs at most J pi^2/(4L), as in Cd62; reduce to zero field and zero twist first, and to the sector estimate L|F_{2L}(2n) − 2F_L(n)| ≤ K' J.

Do not assume completeness of the Bethe ansatz unless you prove what you need; identify the ground state by Perron–Frobenius and continuation, as Cd62 and C200 do.

## Deliverables

- `PROGRESS.md`, kept current while you work.
- `RESULT.md`. Outcome first (the constant and the range), then each claim tagged [proved], [numerical], [heuristic] or [assumed].
- `PROOF.md`, the complete proof, every step checkable by hand. State every external theorem you use with its exact hypotheses and a citation.
- Python check scripts (python3, numpy, scipy) for every numerical claim, including an exact-diagonalization check of the final inequality on random bonds (L up to 12 against 2L as far as feasible, Bethe equations beyond), with one line in `RESULT.md` saying how to run each.

No probabilities, odds or percent-confidence anywhere. Plain prose, no em-dashes.
