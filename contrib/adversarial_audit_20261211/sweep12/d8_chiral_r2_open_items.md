# Sweep 12: d8_chiral_stability round 2 + open ledger items (skeptic agent, 12:45–12:52 UTC)
Scripts and outputs: [scripts_d8/](scripts_d8/).

**A1. Earlier qualifiers kept: pass.**
- t_pert is labelled "not a critical coupling", and the toy ratio is marked withdrawn.
- K15 and the Fock shift are listed under "Not established".
- D=4^{n+4} is still in velocity_scaling item 3. The top-README row 7 does not restate it, which is minor.

**A2. Round-2 verdict table: three soft overclaims.**
- ATTACK C2, the C summary table and velocity_scaling claim 7 say "n=4 agrees (2 %)". But advhf_n4_e14 gives 1.10e23 on the 48×8 grid and 1.39e20 on 64×16, a change of about 800×. A 2 % match against an unconverged run is not convergence. The top README's wording, "n=4,5 not independently converged", is the correct one.
- The "t_res/t_HF ≈ 1.01" lower end comes from that unconverged run.
- n4 e12, which sets the top of the 3.7e22 range, and n4 e13 were never checked independently.

**A3. Recomputation: reproduced.**
- n2 e6 gives 2.38423e7 and t_HF = 1.02399e-4 at both 48×8 and 80×16. n3 e9 gives 2.18388e14, matching the log exactly.
- Cross-check against hf_shift.py, which uses the midpoint rule: Richardson extrapolation gives about 2.47e7, roughly 4 % above Gauss–Legendre. Each method converges, but the two methods agree only to about 4 %.

**B. Open items at HEAD.**
- **70**: still open. d4 README:58–59 says "exchange moves ≤ 0". The correct wording is in labels_r3 README:16 and REPORT:5029.
- **59**: still open.
  - d4 README:23 row 8 Status still says "**exact**", although the statement cell now says "not exact".
  - UPDATES.md:19 still says "adversarially confirmed finite-size precursor". The source row says "broken as a c > 3 claim; unresolved".
- **76**: still open.
  - REPORT:5025 carries both "[proved + numerical]" and "[recalled + heuristic]" for the same clause.
  - signs_r4/hierarchy/README.md:208–209 still says "c = n … at every J/t > 0, including J → 0⁺", untagged.
- **J_L^a − J_R^a**: still missing from resonant_r5/chainbound/README.md §3.2 (l.142–149). It has zero momentum and dimension 1, so only parity or time reversal can exclude it. If it is allowed, the tuning count "(m²−1)²+(m²−1)" is short by m²−1.
