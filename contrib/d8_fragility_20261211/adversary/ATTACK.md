# adversary: independent checks of d8_fragility proxy/, rg/ and vertices/

2026-12-11. Sal Pace (salpace), with Claude Opus 5.5 (team adversary "adversary2") doing the checks and the write-up.
I did not write any of the work checked here. It builds on the external audit
[sweep6/d8_fragility.md](../../adversarial_audit_20261211/sweep6/d8_fragility.md), which I do not redo. The targets are
proxy/ at commit 9b62f6b1 (not yet audited), the chiral threshold in rg/, and one n = 3 vertex coefficient.
Tags: [exact], [numerical] and [heuristic] as in proxy/README.md. [rerun] means I reran an existing script;
[independent] means my own code or an older, independent code path.

## Verdicts

| # | claim | verdict |
|---|---|---|
| P0a | proxy: ε(k+π) = (−1)^F ε(k); odd F bipartite and nested; even F two chains with N_even and N_odd conserved | **survives** [exact] |
| P0b | proxy: "The Fermi momenta are those of the walk-1/8 members", so the F = 4 proxy stands in for n = 6 | **broken as a stand-in** (§1) |
| P1 | F = 3, V > 0: a π-CDW gaps all three pairs from V ≈ 0.5; D₂ > D₁, not pairing | **survives** |
| P2 | F = 3, V < 0: no gap at −0.5 and −1 | **survives** as "no gap visible at ξ_χ ≲ 42" (already worded that way) |
| P3 | detuning every pair sum by ≥ 0.17 removes the F = 3 gap (L = 48) | **survives at L = 96 and 120** (no CDW order; S deficit 0.05 against the DMRG control; D₁ falls to 0.020 at L = 120). A smaller detuning, 0.06 ≈ 1/ξ_base, also shows no gap. Wording change: D₁ − D₁free at one L is shell-dominated, and only ξ ≲ 25 is excluded (§2) |
| P3' | Cooper resonance alone (A0.15n) gives no gap at L = 48 | survives as stated (L = 48 only; not rerun) |
| P4 | F = 4, V = −0.5: pairing, D₁ ≫ D₂ ≈ free | **survives inside the proxy** (χ-converged, not a boundary state); **does not transfer to n = 6** (§1) |
| P4' | F = 4 C0.15n "removes" the pairing | survives weakly: the C0.15n data are not converged (D₁ = −0.028 < 0) |
| P5 | F = 4, V = +1 unresolved | survives (honest negative) |
| R1 | rg chiral n = 2: survival for t < 1.12e-3 | **broken** (still stated in rg/README items 5 and 6). Corrected t_c = 1.35e-4 (my rerun) |
| R2 | rg chiral n = 11: t_c ~ 1e-14 to 1e-12 | **survives only with wording change**: a cross-family extrapolation that also omits the induced vertex |
| R3 | rg: real members run away at every t > 0 | **survives; the induced vertex has the same sign and strengthens it** (wall n = 2, n = 2 coef) |
| R4 | rg item 3 column "weak coupling needs t ≪ 3.6e-4" (wall n = 2) | **broken**: the first-order vertex is the leading one only for t ≲ 1e-7 |
| V1 | vertices: tier E₀/\|T00\| = 5.612e14 at n = 3; cross-junction c†_{L0}c_{R0} = −0.1256 | **survives** [independent] |

## 1. The one-band proxies do not have the real members' chirality pattern (P0b, P4)

[exact, from rg/fermi_*.json] In **every** real walk-1/8 member (n = 2, 3, 4, 5, 6, 10), sgn v = sgn k at every
Fermi point. In cyclic order the points are L…L R…R (n = 6: LLLLRRRR). A single band must alternate R and L around the
circle, so no one-orbital proxy can have this pattern. Two consequences follow, with the k → π − k symmetry and
reciprocity of the real sets:

* **Every real member is π-nested.** For each right mover k_R, k_R − π is a left mover with the same |v|. The
  mismatches are |Δk| = 9e-9 (n = 2), 2e-9 (n = 3), 4e-10 (n = 4), 1e-10 (n = 5), 2.6e-11 (n = 6), 1.3e-13 (n = 10),
  and relative |v| differences 2e-8 down to 2e-13 (`scripts/chirality.py`, 60 digits). These
  channels switch off only at ℓ ≈ ln(Λ/Δk) ≈ 15–28.
* **The F = 4 proxy is not π-nested** (ε(k+π) = +ε(k) maps R to R). Counting the exactly resonant non-forward quartic
  processes (`scripts/chirality.log`):

  | set | chirality order | π-nested | RL↔RL | RR↔LL (umklapp type) | RR↔RR + LL↔LL |
  |---|---|---|---:|---:|---:|
  | real n = 3 | LLLRRR | yes | 5 | 3 | 0 |
  | proxy F = 3 | LRLRLR | yes | 5 | 3 | 0 |
  | real n = 6 | LLLLRRRR | yes | 10 | **8** | 2 |
  | proxy F = 4 | LRLRLRLR | **no** | 16 | **0** | 4 |

  The F = 3 proxy has the same resonance counts as real n = 3. The F = 4 proxy has none of real n = 6's eight
  umklapp-type resonances and no π-nesting, and it has six extra RL↔RL resonances. Those extra resonances are the
  inter-sublattice pair channels of its two decoupled chains.

The real n = 6 band has nothing like the proxy's sublattice structure. Its Fermi points sit on orbital 5 of a
six-orbital cell (weight 1 − 7e-6). Its kinematics are those of the *odd*-F proxy (nested), not those of the even-F
proxy. So:

* **P4 (F = 4 pairing at V = −0.5) is a statement about the proxy only.** It is the relative-charge gap of two
  identical chains coupled by an attraction (one particle per chain in the added pair; see below). That gap needs
  N_even − N_odd conservation and the identical copies, and n = 6 has neither. It says nothing about which channel wins
  in n = 6, where the π-nesting/umklapp channels that gave the full F = 3 CDW gap are present and resonant.
* The rg PREDICTIONS row "F=4 (n=6)" and proxy's "agrees: pairing" check the RG tool against a model. They do not
  test n = 6. (rg's own real-member n = 6 analysis, README item 4, uses the real Fermi data and is unaffected.)

**Wording change, proxy/README.md (Models paragraph), after "F = 4 (n = 6) at filling 3/7.":** add
"The proxies copy the real Fermi momenta but not their chiralities. In every real walk-1/8 member sgn v = sgn k
(cyclic order L…L R…R), which no single band can have. As a result the real members are all π-nested and
umklapp-resonant (n = 6: 8 RR↔LL resonances), like the odd-F proxies. The F = 4 proxy is not nested, has no RR↔LL
resonance and has U(1) × U(1). Its results (in particular the V < 0 pairing) do not transfer to n = 6."
In the Comparison table, change the verdict of the F=4, V=−0.5 row from "**agrees: pairing**" to
"agrees within the proxy; not a test of n = 6 (see adversary/ATTACK.md §1)".

**P4 checks inside the proxy [numerical, `scripts/sector.py`, same model, start and sweeps as fin.py].**
For F = 4, V = −0.5, L = 56 I went from χ = 128 to χ = 256. D₁ went from 0.195 to **0.187** and D₂ from 0.063 to
**0.059** (free 0.051). The truncation fell to 1e-5–3e-5. The sector energies moved by 6e-3–1.1e-2, much less than
the effect. The density difference ⟨n⟩_{N₀+1} − ⟨n⟩_{N₀} puts 0.92 of the added particle in the bulk (the 40 central
sites); it is all on the even chain. The added pair (N₀+2) is one particle per chain, spread uniformly, with 0.38 within
8 sites of the ends against 0.29 for a flat profile. The removed particle (N₀−1) is edge-weighted (0.52 within 8 sites
of the ends). That lowers E(N₀−1), so it biases D₁ **down**, not up. A 1/L fit of D₁ − D₁free between L = 56 and
84 (0.144, 0.127) gives 0.09 at L → ∞. So the proxy's single-particle gap with D₂ ≈ free is χ-converged at the 5% level
and is not a boundary-state artefact. **P4' caveat:** in the C0.15n run (proxy data) D₁ = −0.028 is negative. The
sector energies are non-convex by ≈ 0.05 with truncation 2e-4, so "D₂ ≈ D₁ ≈ free" there means "no gap above an
error of ≈ 0.05". Suggested wording: "Detuning all resonances (C0.15n) removes it within the accuracy of that run
(sector energies non-convex by 0.05 at χ = 128)".

## 2. The F = 3 detuning test (P3): rerun at L = 96

Questions asked: is L = 48 long enough when ξ_base ≈ 10–18? Are the velocities matched? Does the 1/δ ≈ 6 argument
mean anything?

* **Velocities.** Only the *mean* |v_F| is matched (2.36). C0.3n's velocities spread from 1.37 to 4.53, against
  2.13–2.81 for the base. The slowest point has a larger V/v than any base point, which favours a gap. The
  matching therefore does not bias the test towards "no gap".
* **Margins.** The minimum chord between *distinct* pair sums is 0.17 (RL) and 0.19 (RR–LL). The doubled-point
  margin RR_LL (2k_R against k_L + k_L′) is 0.039. That process is Pauli-suppressed (ψ_aψ_a = 0, so it needs a
  derivative and has dimension +1), so "every pair sum" should read "every distinct pair sum".
* **D₁ on open chains is dominated by shell effects, so it cannot decide this alone.** For F = 3 with incommensurate
  Fermi points, the free D₁ jumps around with L. For C0.3n it is 0.0256, 0.0209, 0.0352, 0.0318, 0.0285 and 0.0079 at
  L = 48, 60, 72, 84, 96 and 120. For the base band it runs from 0.0907 down to 0.0074. Proxy's D₁ − D₁free at a
  single L (0.020 against 0.046 for the base) is therefore weak evidence either way. The decisive diagnostics are the
  entropy deficit against a **DMRG** V = 0 control at the same L and χ, and the CDW order parameter.
* **L = 96, χ = 192, V = 0.5 (mine) [numerical].** For C0.3n, D₁ = 0.0401 against free 0.0285. The DMRG V = 0
  control at the same L and χ gives D₁ = 0.0287, so the DMRG error on D₁ is 2e-4. S_mid = 2.396 against **2.447 for
  the DMRG V = 0 control**: a deficit of 0.05, while the base band at L = 96 has S_mid = 2.006, 0.44 below this
  control level. The staggered density in the central half is 3e-9; the base has ⟨n_A − n_B⟩/2 = 0.17. At **L = 120, χ = 160: D₁ = 0.0196** (free 0.0079). The staggered density is 8e-4. So D₁ has fallen
  to half its L = 96 value, well below the base band's D₁ (0.137 at L = 48 and 0.096 at L = 96, with D₁ − D₁free ≈
  0.05–0.06 at both). No χ = 160 V = 0 control was run at L = 120, so S_mid = 2.196 there is not used.
* **A smaller detuning, C0.1n** (distinct-sum margins 0.062 and 0.065, so 1/δ ≈ 16 ≈ ξ_base; velocities 1.89–3.31,
  mean matched), V = 0.5. Results by length:
  * L = 48, χ = 128: D₁ = 0.0387 (free 0.0402).
  * L = 72, χ = 160: D₁ = 0.0488 (free 0.0357).
  * L = 96, χ = 192: D₁ = 0.0354 (free 0.0133), and S_mid = 2.367 against 2.440 for the DMRG V = 0 control (a
    deficit of 0.07).
  The staggered density stays ≤ 8e-6. At L = 120, χ = 160: **D₁ = 0.0166 against free 0.0156**. So even at 1/δ ≈ ξ_base there is no π-CDW and no large entropy
  deficit at L = 96.
* **The 1/δ argument.** With δ = 0.17 and the rg cutoff Λ = 0.1 < δ, the detuned processes are never resonant inside
  the patch, and 1/δ ≈ 6 is only 2–3 × below ξ_base. The C0.3n test is "far from resonance", not "just past 1/ξ".
  C0.1n shows that detuning by δ ≈ 1/ξ_base already removes the CDW at L ≤ 96. That supports proxy's sentence
  qualitatively, but it is still a statement at L ≤ 120 about a gap that, if present, has ξ ≳ L/4.
  **Wording change, proxy/README.md item 3, bold sentence:** "So the F = 3 π-CDW is a resonance (nesting/umklapp)
  effect. Once every distinct pair sum is detuned by 0.17 (1/δ ≈ 6 cells), or by 0.06 (1/δ ≈ 16 ≈ ξ_base; adversary
  run), there is no CDW order and no comparable entropy deficit up to L = 96–120. This excludes a gap with ξ ≲ 25, not
  a longer one."

## 3. rg chiral threshold (R1, R2, R3, R4)

**Rerun of the audit's induced-vertex flow** [rerun; `scripts/proj.py`, `scripts/induced.py`, copied from
sweep6/scripts_a with paths repointed; the coupling |2W| was read from the json monomial n_{R0}n_{R1}].
* coef n = 2, |2W| = 9.1407e5 (|T00| units), Λ = 0.1, ℓ_max = 7.255. The first-order Cooper entry is +66.61 per t².
  The induced entry is **+2.372e11 per t⁴**: same sign, equal to the first-order one at t = 1.7e-5. Survival holds for
  t ≤ 1.34e-4. The flow runs away at t = 1.36e-4 (ℓ = 6.0), 1.5e-4 (ℓ = 3.9) and 2e-4 (ℓ = 0.76)
  (`bisect_coef_n2.log`, `induced_coef_n2.log`). So **t_c = 1.35e-4**, a factor 8.3 below 1.12e-3. This agrees with
  the lemmaE chiral_numerics value 1.344e-4 (audit ½ normalisation; 1.13e-4 in their own normalisation). The audit's
  quoted "runaway at t = 1e-4, survival t ≤ 8e-5" is slightly low: with its own script, t = 1e-4 and 1.3e-4 survive.
  The order is t_c ≈ 1e-4 either way. The Fermi-point shift bound of chiral_numerics (residual |δk| reaches Δ/4 at
  4.1e-5) is stricter still.
* wall n = 2, |2W| = 6.6702e7: the induced Cooper entry is **+2.555e15 per t⁴** against **+54.39 per t²**, so the sign
  is the same. The ratio induced/first is 0.47 at t = 1e-7 and 47 at 1e-6. Flowing with both, the runaway comes earlier:
  ℓ = 4.4e6 at t = 1e-7, against s*/(Ct²) = 6.5e6 for first order alone. **R3 survives and strengthens.** **R4:** the
  first-order vertex is the leading one only for t ≲ 1e-7, not "t ≪ 3.6e-4".

**rg/README.md still states the broken numbers.** These are the exact wording changes:
* Item 5, first bullet: replace "No coupling reaches 1 if **t < 1.12e-3**." with "With the first-order vertex alone, no
  coupling reaches 1 if t < 1.12e-3. That vertex is not the leading one above t ≈ 1.7e-5: the second-order vertex
  induced through orbital 0, −(2Wt²)²χ₀₀/2, has the same sign and dominates. With it included, survival holds only for
  **t ≲ 1.3e-4** (sweep6 audit; adversary rerun 1.35e-4; lemmaE chiral_numerics 1.13–1.34e-4). The Fermi-point shifts
  limit this further to t ≲ 4e-5."
* Item 5, second bullet: replace "[heuristic extrapolation]" with "[heuristic cross-family extrapolation,
  unverified]". After "t_c ~ 1e-14 to 1e-12" add "(walk-1/8 Γ values applied to the walk-1/2 chiral family, first-order
  vertex only; the induced tier-0 vertex, which grows as E₀² with E₀/|T00| rising ≈ 1.7e7 per bit, is not included,
  so this is at best an upper bound on the true t_c)".
* Item 6: replace "pushes t_c down to ~1e-3 (n = 2) and ≪ 1e-12 (n = 11, extrapolated)" with "pushes t_c down to
  ~1e-4 (n = 2, including the induced vertex) and, by cross-family extrapolation of the first-order vertex only,
  ≪ 1e-12 (n = 11)".
* Item 3, table: rename the column "weak coupling needs" to "first-order vertex window (not the validity window)",
  and add "For wall n = 2 the induced vertex equals the first-order Cooper vertex at t ≈ 1e-7; for n ≥ 3 this was
  not checked."
PREDICTIONS.md contains no chiral threshold and no n = 11 number, so it needs no change.

## 4. vertices spot check (V1) [independent]

* `scripts/vcheck_n2old.py` reruns the **older, independent n = 2 code** `d8_microscopic_matching_20261207/coefficient_check.py`
  (hard-coded N = 2, its own word contraction), re-parameterised to the walk-1/8 wall member (D = 4096, walk 1/8,
  termination 0). Its g² block reproduces the scalar-tree band exactly (assert). It gives |T00| = 2.38926e-35,
  E₀ = **7.968367e-28** in absolute units (claimed 7.9684e-28 for every n), E₀/|T00| = **3.3351e7** (claimed 3.335e7)
  and the L0↔R0 hop = **−0.125578** |T00| (claimed −0.1256).
* `scripts/vcheck_n3.py`: |T00(n = 3)| from the certified `check_finite.transfer` (not junction.py) is
  1.419941e-42, matching the json. The model_wall_n3 monomials give n_{R0} and n_{R1} = 5.611758e14 and
  n_{R0}n_{R1} = −1.122352e15 = −2W, so the tier is exactly W(n_R0 + n_R1 − 2n_R0n_R1) with **E₀/|T00| = 5.6118e14**.
  Then **E₀·|T00| = 7.968367e-28**, identical to 7 digits with the independent n = 2 code. The n = 3 cross hop is
  −0.125640.
* What this does not check: the n = 3 junction itself was not recomputed. The agreement in absolute units with an
  independent code at n = 2, together with the claimed n-independence, would fail if the n = 3 junction or its
  normalisation were wrong. vertices/xcheck.py already compares a literal-chain rational H4 with junction.py at n = 3.

## 5. Reproduction

From `scripts/`, with OMP_NUM_THREADS=1:
* `python3 proj.py model_coef_n2.json; python3 induced.py model_coef_n2.json 914065.1562444477 <t list>`, and the same
  for `model_wall_n2.json` with 66701656.02507344 (about 1 min each).
* `python3 chirality.py` (seconds). `python3 vcheck_n2old.py` (3 s), `python3 vcheck_n3.py` (seconds).
* `python3 sector.py F VAR V L CHI DN` runs one sector of proxy/fin.py and writes `../data/sec_*.json`, with
  densities and the entropy profile. L = 96, χ = 192 takes about 6 min per sector; L = 56, χ = 256 about 2 min.
  It does not write to proxy/data.
* The runs behind §1–2 (all with V = 0.5 unless noted, sectors N₀ and N₀ ± 1; F = 4 also N₀ ± 2):
  * C0.3n: L = 96, χ = 192, including V = 0 controls; L = 120, χ = 160.
  * C0.1n: L = 48/128, 72/160, 96/192 and 120/160, plus a V = 0 control at L = 96.
  * F = 4 base, V = −0.5: L = 56, χ = 256.
  The outputs are in `data/sec_*.json`.
