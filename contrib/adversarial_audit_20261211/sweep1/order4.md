# Adversarial audit: contrib/qubit_order4_loophole_20261211 (order-4 loophole)

**One line:** The default-jet facts all hold: 8/3 at gap 3 (q=1), 4 at gap 4 (q=3), purely two-body, diagonal, no L-artefacts. The step "enlarging P4 = tuning that single penalty to zero, giving P4 = P_{not 1,2} on both branches" is **unsupported (gap)**. The only clean knob is the branch parameter q itself, and V3 = (2/3)(q-3)^2 and V4 = (q-1)^2 are never both zero. A nonlinear search over NN jets with the order-1 scale fixed found no admissible zero.

All code is my own (it does not import micro.py). The bond is rebuilt from the documented definition and the jets come from higher_jets.series. Scripts are in /tmp/audit/order4/.
* `eff4.py`: nested static Schur. P2 is taken as the numerical null space of S2, so no occupation-basis assumption is made.
* `ed8.py`: full ED at small ε with Richardson extrapolation. It does not use the Schur machinery at all.

| # | Sub-claim | Verdict | Evidence |
|---|---|---|---|
| 1 | P2 = all gaps ≥3; order-4 values 8/3 (q=1, gap 3) and 4 (q=3, gap 4) | **survives** | `run1.py`: S1=0, S2 ≥ 0 with smallest nonzero eigenvalue 2, null space aligned with occupation states, \|P2\| = 98/144/211/453 at L = 12/13/14/16, K3 = 0 on P2. Independent ED at L=9 (`ed8.py`): eigenvalue/ε^4 multisets {0×19, 8/3×9, 8×3} at q=1 and {0×22, 4×9} at q=3. Both match the two-body prediction exactly. |
| 2 | No finite-size aliasing | **survives** | K4 is identical at L = 10, 12, 13, 14, 16 (gap-3/4 values unchanged; distances 5..L/2 give 0). Their "sep 9" (q=1) and "sep 8" (q=3) lines at L=12 are the same pair counted around the ring (12-3, 12-4). That is double listing, not physics. Order-4 processes span far less than L. |
| 3 | Purely two-body (no three-body order-4 terms) | **survives** (default jets) | K4 diagonal = V·#(gap-g nearest pairs) for every N ≥ 3 state; max deviation 1e-8 at L ≤ 16. Examples: (3,3,3,3,4) at q=1 gives 32/3, (4,4,4,4) at q=3 gives 16. ED agrees, e.g. the three-pair state at L=9 gives 8.003. |
| 4a | No off-diagonal / number-changing order-4 terms in P2 | **survives** (default jets) | K4 off-diagonal max is exactly 0 at L = 12–16. ED would show any hidden off-diagonal part as split eigenvalues, and none appear. |
| 4b | Default jets are generic | **survives at first order** | `lin.py` / `generic.py` (L=10): impose only S1=0, P2 rows of S2 = 0, K3=0, and zero vacuum and one-body K4. The admissible tangent space has dimension 25 of 48 real NN jet parameters, and every first-order change of K4 in it is proportional to the gap-g pair penalty (rank of anything else = 0, both branches). Not checked: whether second-order effects switch on other two-body gaps. The q-scan shows they do, via V4 = (q-1)^2. |
| 5 | The penalty can be tuned to zero inside NN bond space with order-1/2 constraints kept, giving P4 = P_{not 1,2} on both branches | **gap: not demonstrated, evidence against** | (a) `qscan.py`: along the branch parameter q (=p2, with the default counterterms) V3 = (2/3)(q-3)^2 and V4 = (q-1)^2 exactly. These are perfect squares with different roots, so q only trades one penalty for the other. Re p2 is the only single admissible parameter with dS2[P2] = dK3 = 0 that moves V3. (b) A linear admissible direction does exist (`lin.py`: a1-b1 scale, v2, u2, t2, a3-b3, u4, t4). (c) Nonlinear least squares (`tune2.py`, 13–15 params, L=10) for S1 = S2[P2] = K3 = K4 = 0. With the order-1 scale free, it flows to a1, b1, p2 → 0, where the order-2 gap closes (S2 gap 0.15 on P\P2): a degenerate rescaling, not a solution. With a1=1, b1=-1 fixed, both branches stall at the same point: cost 2.56, S2 rows on P2 = 0.089 (order-2 constraint broken), V5 = -0.65, V3 = -0.13, with runaway v2 ~ 600 and order-3/4 couplings ~10^3. Random starts lose P2 (S2 not PSD). This is a local search, so it is not a no-go proof. The authors must show an explicit jet. |
| 6 | "Both branches" | **gap** | On q=1 the target needs V3 → 0 with q=1 kept. On q=3 it needs V4 → 0 with q=3 kept. The q scan shows these are different conditions. In either case it is unchecked whether the tuned jet keeps the ε^6 resonance structure (K_m with m=4/3) that defines the branch. |

## What the authors must supply

* An explicit jet at fixed q, with S1 = 0, P2 unchanged and S2 gapped on P\P2, K3 = 0, and K4 ≡ 0 on all of P2. Since V3 and V4 are perfect squares, they should identify the underlying amplitudes and show both can vanish.
* After that, the ε^5 and ε^6 structure on the enlarged P4 = P2.

Their p4probe.py itself is clear and reproducible, apart from the duplicated sep 9/8 lines.
