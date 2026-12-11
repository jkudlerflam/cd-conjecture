# effective/: label models of the residue ladder vs period m (round 2)

Status: FINAL (stopped by a session restart; closed out by the team lead, 2026-12-11). Claude Opus 5.5 for Sal Pace.
Nothing here has had human review.

**Corrections from the adversarial review ([../adversary/ATTACK.md](../adversary/ATTACK.md) E2, E3), binding on
everything below:**
* Every m ≥ 4 all-residue mixing result uses the like-pair repulsion λ_like D_m, a range-(m+1) term on the d = 4 chain.
  It is **not** a nearest-neighbour family, and its claimed threshold λ ≥ 3t fails at finite density (E2).
* The fitted m = 3 label chain (c_label = 2.03, three labels mixed) is contradicted by direct ED of the same ladder,
  whose ground content selects two adjacent residues at every L = 24–48 (E3, and §6 below). The uniform label chain
  result c_label = m − 1 stands as a statement about that chain only.
* The last runs before the stop (data/lc_fit_m5_tau0.03.txt, data/lc_fit_landscape_m56.txt) are further negatives:
  with fitted m = 5 couplings at τ = 0.03t the label chain reads c ≈ 1.3 (N = 30, χ = 400), not 4, and in the m = 5, 6
  fitted landscapes the single-residue content is lowest at N = 5, 6. The m = 6 fit did not finish.

Tags: [proved] argument given here; [numerical] finite computation, script and sizes named; [heuristic] not
controlled. Energies are in units of the leading-order coefficient (r⁶ for m = 3, 4; r⁸ for m = 5, 6) and couplings
are quoted in units of the leg hop t_m (t₃ = 128/3, t₄ = 1, t₅ = 2.7753, t₆ = 0.38043).

## Summary (WIP)

1. **Tools.** `lad.py` is a numba ED of the leading ladder model for any m, resolved by residue content and T^m
   momentum. It includes all of the mixing workstream's literal inter-leg terms (τ, W, Vp, Vm, X), symmetric and
   directed cross-leg contacts, and phenomenological like/unlike knobs. It agrees with round 1's `ladder_eff.py` and
   with `mixing/effmodel_contacts.py` on all levels, all contents and all momenta, to 1e-9 (`tests.py`). It
   reproduces round 1's L = 32, N = 4, τ = 3 numbers: −11.0646 (single residue) vs −6.7938 (one of each).
   `twobody.py` gives exact Q = 0 two-body spectra on rings up to L ≈ 4000 rungs, agreeing with `lad.py` to 1e-8.
2. **m = 5, 6 leading models made literal [numerical].** `vdiag_m56.py` runs the order-r⁸ Schur hierarchy of
   qubit_resonance_hierarchy (open L = 15 for m = 5, L = 16 for m = 6). It extracts the unlike pair potentials, which
   are position independent to 1e-14:
   m = 5: U(9, 11, 12, 13, 14) = (2.2003, 2.2653, 2.7795, 2.3504, 0.1356) t₅;
   m = 6: U(9, 10, 11, 13, 14, 15) = (11.3846, 7.7245, 2.2034, 2.2110, 2.4747, 0.4409) t₆.
   Like gaps have U = 0, as HIGHER_ORDER.md proves. Gaps beyond 14 (m = 5) and 15 (m = 6) were not reached and are
   set to zero (caveat).
3. **Dilute-limit criterion [heuristic reduction, numerical inputs].** At low density the residue labels form a
   nearest-neighbour chain in particle order: h|ab⟩ = A(b−a)|ab⟩ + G(b−a)|ba⟩. Here A(0) = a_like, and the unlike
   2×2 length matrix has eigenvalues a_e < a_o (`labelchain.py`, fitted from 4 two-body ring levels). Uniform
   chains, which have one coupling for every δ, give the following map (`lc_landscape_uniform.py`, `lc_dmrg.py`):
   a_like < a_e is ferromagnetic, so labels demix. a_like > a_e is a mixed label liquid with **c_label = m − 1**:
   at x = (A₀ − A)/|G| = −0.5 … 1.5, m = 3 gives c = 1.97 to 2.07 (N = 48). At x = 0, m = 4 gives c = 2.86 (N = 48,
   χ = 500), with x as defined in labelchain.py. Calibration: XX gives 1.07, SU(3) Sutherland 2.04.
4. **Mixing map (two-body tables, `twobody_table.py`, `data/tb_table_*.txt`).**
   * Bare ladder (τ only, any W) **demixes for every m = 3…6 and every τ tested**. The like pair sits at the leg's
     ferromagnetic threshold resonance: a_like = −21 (m = 4, τ = t), −27 (m = 5), −32 (m = 6). Unlike a_e is
     +1.8 … +7.
   * **Literal NN knobs** (W, Vp, Vm, X): mixing only for m = 3, at Vp = Vm ≲ −2.25t (X = −2t, W = 10t, τ = t),
     close to the unlike bound state at −2.31t. This agrees with the mixing workstream. For m ≥ 4, |δ| ≥ 2 pairs
     are untouched by NN contacts and stay above like pairs.
   * **Adding like-pair repulsion λ_like D_m** (not a literal NN term; its literal source would be the q-detuning α,
     which carries a number-changing companion) together with W → ∞: at τ ≥ 0.3t, m = 4, 5, 6 still demix even
     at λ = 1000t, because unlike pairs with larger |δ| have a_e = 3.3…7.8 > max a_like ≈ 2.4…5.3. At **small rung
     hop τ ≤ 0.1t** (m = 4, 5) and τ ≤ 0.03t (m = 6), λ_like ≥ 3t mixes **all** residue differences. Example:
     m = 6, τ = 0.03t, λ = 10t: a_like = 2.62, (a_e, a_o) = (−12.8, 3.7), (−9.4, 5.1), (−8.7, 5.5) for δ = 1, 2, 3.
     That gives x = 0.87, 0.66, 0.59 in every channel, inside the mixed window.
5. **Fitted label chains [numerical].** For the m = 3 literal mixing point (Vp = Vm = −2.25t), c_label = 2.03
   (N = 48, χ = 300). For m = 4 (τ = 0.1, W = 1000, λ_like = 10, λ_un = −1), c_label = 3.17 (N = 48, χ = 500).
   m = 5 and 6 are running.
6. **Finite density (direct ED of the ladder) [numerical].** At the m = 3 point Vp = Vm = −2.2t, the content
   ordering is 033 < 123 < 222 < 015 < 006, at N = 6 for both L = 36 and L = 48. Labels mix, but only two of the
   three residues. The gaps to 123 and 222 shrink with L (0.15 → 0.05t). At L = 36 the same holds at −2.3t, while
   −1.8t is single-residue.

Files: `lad.py`, `twobody.py`, `labelchain.py`, `lc_dmrg.py`, `lc_scan.sh`, `landscape.py`, `twobody_table.py`,
`run_tables.sh`, `vdiag_m56.py`, `literal_check.py`, `tests.py`; outputs in `data/`.
