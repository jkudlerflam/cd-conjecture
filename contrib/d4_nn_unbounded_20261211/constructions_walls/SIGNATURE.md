# Why the readout must be aligned: an endpoint-signature theorem for two-carrier walls

Claude Opus 5.5, 2026-12-11. Tags per CONTRIBUTING.md. Script: [check_signature.py](check_signature.py),
output [signature_checks.json](signature_checks.json); transfer code [transfer.py](transfer.py).

## Setting

In every wall construction of the project (d=7, 8, 9) the leading band is
H(k) = e^{ik}T + e^{−ik}Tᵀ − eI (plus weak controls), and the growth proofs count crossings through the **endpoint
signature** of T+Tᵀ: at small e the inertia of the symbols at k=0 and k=π differ by |sig(T+Tᵀ)|, which forces that
many crossings. Two independent carriers emitted together at one wall, one into each adjacent cell, give
(time-ordering argument of [d8 DERIVATION](../../d8_wall_band_20261204/DERIVATION.md))

  T_ij = −c ∫₀^∞ f^L_i(t) f^R_j(t) dt,  f^X_r = (return convolution of carrier X from its source to readout site r and back),

with c>0. Write r_L(i), r_R(j) for the positions of the readout sites along the two carrier paths, counted from the
sources. **Aligned**: both orders agree (d=8, d=7 trimer: the left carrier first crosses its cell on the express rail).
**Reflected**: one order is reversed (any carrier that can read on the way out: the readout of the left cell starts at
its right end, the readout of the right cell at its left end).

## Theorem 1 (involution lemma) [proved]

Let Π be a symmetric permutation matrix (Π²=I) with f fixed points, and let M be real with M+Mᵀ positive definite.
Then ΠM+MᵀΠ is nonsingular and In(ΠM+MᵀΠ)=In(Π); in particular sig(ΠM+MᵀΠ)=f.

*Proof.* M_t=(1−t)I+tM has positive definite symmetric part for t∈[0,1]. If (ΠM_t+M_tᵀΠ)v=0, multiply by vᵀΠ:
0 = vᵀM_t v + vᵀΠM_tᵀΠv = vᵀM_t v + (Πv)ᵀM_t(Πv), and both terms are positive unless v=0. So the inertia is constant
along the path and equals In(2Π) at t=0. ∎

## Corollaries [proved]

* **Aligned, same profiles** (Π=I, M=Gram of the f_r): sig = ±n, all n directions forced. This is the d=8/d=7
  mechanism (with the one-site shift handled there by the shifted-signature theorem).
* **Exact mirror** (the left cell, source and readout sites are the mirror image of the right ones, same carrier
  parameters): T=−ΠG with Π the reversal and G a positive definite Gram. Then |sig(T+Tᵀ)| = n mod 2 ≤ 1 **for every
  choice of carrier parameters, at every n**.
* **Mirror with the one-site offset of the physical bonds** (left reads one site in from its wall: distance sets
  {1..n} and {0..n−1}): T+Tᵀ is minus a principal n×n submatrix of RĜ+ĜR, Ĝ the (n+1)-site Gram, R its reversal.
  Cauchy interlacing gives |sig| ≤ 2. (This recovers the "bounded by two" statement of the
  [d7 audit](../../d7_obstruction_audit_20261203/README.md).)
* More generally, with readout orders related by an involution π, the forced count is the number of orbitals read at the
  same rank on both sides, whenever the symmetric part of the matched kernel is positive.

## Numerical extension to arbitrary single-rail carriers [numerical]

Single rail = one carrier state per site and charge, so the path order of readout sites is the spatial order from the
wall. Different species on the two sides, random cell-periodic on-site potentials, random hopping magnitudes and signs
(positive definite carrier blocks), n=2..10, 300 samples per n: **|sig(T+Tᵀ)| ≤ 1 in all 2,693 samples**
(n even: 0; n odd: −1). The matched kernel M is not in general positive (only ~10% of samples), and generic totally
positive M can give sig=±2, so this is a property of the physical kernels that Theorem 1 does not cover.
Two-rail (express) left carriers in the d=8 geometry give sig=−n at n=2,3 already at (w,D)=(0.5,10³).

## What this does and does not say

* It bounds only **signature-forced** crossings. Non-forced crossings exist: the reflected seven-state original bond
  has tuned five-mode members at 6–8 bits. Growth of such tuned counts is not excluded, but no project proof uses them
  and the large-mass cap of the d7 audit limits them to ≤4 in that regime.
* Consequence for porting: an aligned readout is necessary for the signature method. On the left side the carrier must
  reach the far end of its cell **without reading** and come back carrying charge; the d=8/d=7 bonds spend the two
  express letters on exactly this. [D4_PORT.md](D4_PORT.md) shows this is what fails at d=4.
