# three_flavour_valleys: three flavours with a two-valley band at d = 4

Status: WIP, final for this round (Claude Opus 5.5, 2026-12-11, for Sal Pace). Nothing here has had human review. Adversary round 2
corrections (V2, V3, V4, Verdict) are applied and marked; see [adversary/ATTACK.md](../adversary/ATTACK.md). Microscopic d = 4: one site = {vacancy 0, flavours 1, 2, 3}, no markers or blocking. c is the
Virasoro central charge of the assumed IR CFT. Tags as in CONTRIBUTING.md.

This folder tests the proposal of [constructions_wires §4](../constructions_wires/README.md): three flavours, each
with the d = 2 two-valley mechanism (NN blockade near the blockade field, direct hop tuned down to the size of the
second-order NNN hop made by pair creation), "up to c = 6 by mode counting".

## Verdict

**Negative for c = 6, and no c > 3 reading** (both conditional on the c–d bound at d = 3 for the label chain, see V3 (corrected after adversary round 2, see adversary/ATTACK.md)). The value 6 is a free-particle count that the d = 4 site cannot
realise. A site holds one particle, so different flavours have infinite on-site repulsion. In the dilute regime the
gas is then impenetrable, the valley index belongs to the common charge sector and not to each flavour, and the
count is c ≤ 2 (two-valley charge) + c_label (three-label flavour chain), and c_label ≤ 2 is assumed, not proved, so
"≤ 4" is conditional (V3 (corrected after adversary round 2, see adversary/ATTACK.md)). This can beat 3 only if the d = 2
two-valley mechanism works in the charge sector, so the proposal at best inherits the d = 2 question, like the
doubling W1. With pair creation alone (no exchange term) and Z2^3 symmetry the flavour order is exactly frozen: the reduced word
in Z2 * Z2 * Z2 is conserved (V2). With the exchange term, at the simple point V/Δ = 4 the extra flavours' vacuum
dressing pushes the onset of density onto the pair resonance. There is no dilute single-particle gas there, and the
numerics read a commensurate, density-1/2 state (V4, V5).

| # | Claim | Tag |
|---|---|---|
| V1 | **F1 does not cap this mechanism, and the mechanism needs pair creation.** With pairing Δ(\|aa⟩⟨00\| + h.c.), the product vacuum is not an eigenstate, so F1's hypothesis fails. If the bond conserves U(1)^3 instead, the product vacuum and its one-particle sector are exact. F1 then gives at most 6 Fermi points in total, and with a flavour-diagonal bond each flavour's band is a single first harmonic with 2 Fermi points. **Two valleys per flavour are impossible in any U(1)^3 d = 4 NN chain over a product vacuum.** Over the dressed vacuum with pairing, H2 for a 3-fold multiplet with ν = 2 allows ≤ 2nν = 12 Fermi points, so one-particle counting allows 6 pairs. The cap comes from many-body physics (V3), not from F1. | [proved] (F1 and H2 applied; hypotheses checked) |
| V2 | **Fragmentation without exchange.** For any bond built only from flavour-diagonal pair creation, hops and diagonal terms (no \|ab⟩⟨ba\|, a ≠ b), the reduced flavour word is exactly conserved: read the flavours left to right and cancel adjacent equal letters, which gives an element of Z2 * Z2 * Z2. There are 3·2^{n−1} words of length n, so the fragmentation is exponential. Pair creation can still convert aa → bb inside one sector. This sharpens nogo A3. An exchange term is therefore required **under Z2^3** (corrected after adversary round 2, see adversary/ATTACK.md): the adversary's enumeration (`../adversary/r2_v2_words.py`) of all 24 Z2^3-allowed off-diagonal two-site operators finds that exactly the 6 exchanges \|ab⟩⟨ba\| break the word. With only S3 imposed, \|ab⟩⟨00\| or on-site \|a⟩⟨b\| also break it. | [proved]; checked on all 4^7 open-chain configurations (`words.py`: 0 violations at J = 0, 36864 at J = 0.3; 382 words) |
| V3 | **Mode count with impenetrable flavours: ≤ 2 + c_label, not 6 (corrected after adversary round 2, see adversary/ATTACK.md).** d = 4 = 1 + 3 leaves no doubly occupied state, so two different flavours can never share a site. In a dilute 1D gas this is the U = ∞ situation: low-energy scattering is fully reflecting, the Ogata–Shiba factorisation applies, and the theory is (spinless charge fermions in the common band) ⊗ (squeezed chain of 3 labels). The common band is flavour independent if the flavours are S3-symmetric, because the NNN hop is flavour diagonal with the same amplitude. The two-valley structure lives in the charge factor, c_charge ≤ 2, the d = 2 question. The label chain has 3 states per particle, with SU(3)_1 (c = 2) if its exchange is antiferromagnetic. c_label ≤ 2 for this squeezed 3-label chain is itself the c–d conjecture at d = 3, which is unproven (and in tension with the team's premise that the d = 2 two-valley chain beats c ≤ d − 1), so the total "≤ 4" is conditional on it. Label transmission happens through the exchange J at adjacency, with no doublon, so the earlier claim that six channels "require double occupancy (d ≥ 5)" is withdrawn. The factorisation needs J_eff ≪ E_F (roughly J t/V² ≪ t, ≈ 0.01 at V/Δ = 4, J = 1): a parameter condition, not a d-count. Valleys ±k₀ collide at finite relative momentum, so only lattice impenetrability (no passing without J), not reflection at k → 0, supports the factorisation. | [heuristic]; c_label ≤ 2 assumed (c–d at d = 3) |
| V4 | **Exact SW data and the V/Δ = 4 failure.** In particle language the bond is h = V n⊗n + (ε0/2)(n⊗1 + 1⊗n) + Σ_a[iΔ(\|aa⟩⟨00\| − h.c.) − iδ(\|a0⟩⟨0a\| − h.c.)] + J Σ_{a≠b}\|ab⟩⟨ba\|, with V = 4V_zz and ε0 = 2(hz − 2V_zz). At second order: NNN hop t2 = −Δ²/(2V + 2ε0), equal to −1/(4hz) at V_zz = 1, the same for every flavour; pair denominator V + 2ε0, equal to 4(hz − 1) at V_zz = 1, so pairs are resonant at hz = 1; vacuum dressing −n_f Δ²/(V + 2ε0) per bond. The effective single-particle cost relative to the dressed vacuum is f(hz) = ε0 + n_f Δ²[4/(V + 2ε0) − 2/(2V + 2ε0)]. At V_zz = 1 this is 2hz − 4 + n_f[1/(hz − 1) − 1/(2hz)]: 0.54 at the d = 2 wedge (n_f = 1, hz = 1.74), but ≥ 2.2 for all hz > 1 when n_f = 3 at second order (minimum f = 2.2106 at hz = 2.135, confirmed by the adversary's `r2_v4_sw.py`). Caveat (corrected after adversary round 2, see adversary/ATTACK.md): for hz ≲ 1.5 the expansion parameter Δ/(4(hz − 1)) is ≥ 1/2, so the bound there is a second-order statement only; the ED onset between hz = 1.0 and 1.4 lies where SW is invalid and is consistent with, not derived from, this. **With three flavours at V/Δ = 4 a single particle never becomes as cheap as in the d = 2 wedge before pairs go resonant.** A dilute two-valley gas needs a larger V/Δ. | SW coefficients [proved] (second order); the conclusion at Δ/V = 1/4 [heuristic], consistent with V5 |
| V5 | Numerics at V/Δ = 4, δ = 3/16, J = 1 (results below). | [numerical] |

## The bond (orig frame; 34 nonzero entries of the 16 × 16 matrix)

    h = Σ_{a=1}^{3} [ A X_a⊗Y_a + B Y_a⊗X_a ] + V_zz Z⊗Z − (hz/2)(Z⊗1 + 1⊗Z) + J Σ_{a≠b} |ab⟩⟨ba|,
    X_a = |a⟩⟨0| + |0⟩⟨a|,  Y_a = i|a⟩⟨0| − i|0⟩⟨a|,  Z = 1 − 2n,  n = Σ_a |a⟩⟨a|,  A = (1+δ)/2,  B = (1−δ)/2.

With flavours 2 and 3 removed this is exactly the d = 2 four-term chain (`check_bond.py`: ring L = 6 spectra agree
to 2e−5 with flavours 2, 3 lifted by 2·10^5, the residue being O(1/ε) virtual pairs). Exact symmetries: Z2^3
(flavour parities), S3 (flavour permutations), translation. Real parameters: δ, hz, J (and V_zz); six operator
families. The site rotation u_j = diag(1, i^j, i^j, i^j) makes the chain real with a 2-periodic bond (checked: ring
L = 8 spectra agree to 2e−13). All DMRG runs use that frame.

## Numerics

Method: TeNPy 1.1.1 iDMRG, Z2^3 conserved, real frame, finite-entanglement scaling c = 6 dS/d ln ξ, with ξ the
charge-neutral transfer-matrix length (`fes.py`). Calibrations in the same code: SU(4) ULS (4-site cell) gives slopes
2.90, 3.06 (χ 32→64→128), fit 2.98 (c = 3). The d = 2 control is the d = 4 bond with flavours 2, 3 lifted
(eps = 10^4) at δ = 1/8, hz = 1.7395, inside the d = 2 wedge. Its energy is −1.0100670 at χ = 128, equal to the
d = 2 folder's −1.0100667 at χ = 128. Slopes are 0.84, 1.41, 1.98, 2.26, 2.30 (χ 32→200), fit over χ ≥ 96 2.16. The
d = 2 folder reads 1.997 ± 0.044 with chirality pinning. Scatter is about ±0.3.

Results at V_zz = 1 (V/Δ = 4), δ = 3/16:

| point | cell, init | χ | E/site | S | ξ | densities (0; 1, 2, 3) | reading |
|---|---|---|---|---|---|---|---|
| J = 0, hz = 0.8 | 2, vacuum | 32 | −0.97990 | 0.79 | 71 | 0.498; 0.490, 0.006, 0.005 | S3 broken: one flavour is chosen, so the chain reduces to a d = 2-like chain (V2 sector selection) |
| J = 0 and J = 1, hz = 1.6 to 2.6 | 2, vacuum | 32 | – | 0.2 to 0.4 | < 1 | particles 0.09 to 0.19, all virtual pairs | gapped dressed vacuum (`data/scan_J*.jsonl`) |
| J = 1, hz = 1.0 | 4, vacuum | 32, 64 | −1.011638, −1.011776 | 1.672, 1.906 | 4.66, 8.12 | 0.4999; 1/6 each | S3 symmetric, **density locked at 1/2** (commensurate); one slope **2.5** |
| J = 1, hz = 1.0, δ = 1 (single valley) | 4, vacuum | 32 | −1.29249 | 1.945 | 3.18 | 0.498; 1/6 each | dense, same density |
| J = 4, hz = 0.6 to 1.4 | 2, vacuum | 32 | erratic | – | – | ~0.3 each | not converged, discarded |

Ring ED, L = 8 (`ed_labels.py`, run interactively, output not saved): at hz = 1.0 the ground state has N = 4. At J = 0
the gaps are 10^−4 (fragmentation) and p_same = 0.75, a flavour-ferromagnetic tendency. At J = 1, p_same = 0.23, below
the uncorrelated 1/3, so antiferromagnetic labels. At J = 4, N = 6 and p_same = 0.11. At hz = 1.4 the ground state is
the dressed vacuum, with N ≈ 1.8 virtual and gap 0.48. So particles appear only between hz = 1.0 and 1.4, right next to
the pair resonance hz = 1 of V4, and at hz = 1.0 they sit at the commensurate density 1/2. This is the V4 failure:
there is no dilute single-particle gas.

c evidence for the one S3-symmetric gapless-looking point (J = 1, hz = 1.0): a single FES slope of 2.5 between
χ = 32 and 64. ξ is only 8 and the χ = 96 step did not finish in the budget (> 25 min with four jobs sharing four
cores). This is **not** a c reading; it is compatible with 2 (SU(3)_1 labels on a locked charge) or 3 (1 + 2) within
the ±0.3 calibration scatter plus the short-χ drift seen in the d = 2 control (0.84 → 2.3). Nothing reads above 3. Runs
at hz = 0.9 and 1.1 (4-site cell) and a V_zz = 2.5 (V/Δ = 10), δ = 0.08, J = 2.5 hz scan did not finish their first
χ = 32 step within about 25 minutes and were stopped; no data.

## Most serious objection

V3 is a heuristic about the dilute limit. Away from it, for example at J comparable to V where antisymmetric adjacent
flavour pairs are unblockaded, the gas is not dilute and the U = ∞ factorisation does not apply. I have no argument
that a dense three-flavour state cannot carry more than 4 modes, and I did not test such points beyond one coarse,
badly converged χ = 32 scan at J = 4 (`data/scan_J4.jsonl`: erratic energies, discarded). The numerics cover one
blockade ratio (V/Δ = 4); the V/Δ = 10 scan did not finish, so a large-blockade window is untested. By V3,
though, such a window could give at most c = 2 + c_label (4 if c_label ≤ 2, the c–d bound at d = 3), and only if the
d = 2 two-valley mechanism already works (corrected after adversary round 2, see adversary/ATTACK.md).

## Files (run from this folder)

| file | what | runtime |
|---|---|---|
| `tfv.py` | bond, rot frame, qubit bond, SU(4) swap, sparse ring Hamiltonian | – |
| `check_bond.py` | d = 2 reduction, rot-frame reality and equivalence, Z2^3, Hermiticity | 15 s |
| `words.py` | reduced-word conservation at J = 0 (V2) | 10 s |
| `ed_labels.py L Js hzs` | ring ED, label correlation p_same (the probability that consecutive particles share a flavour) | ~100 s per point at L = 8 |
| `fes.py tfv key=val chis=... init=...` / `fes.py su4 init=0,1,2,3` | iDMRG FES | χ ≤ 128: 3 to 15 min (4-site cell slower) |
| `scan.py`, `scan2.py` | χ = 32 hz scans (2-site, 4-site cell) | ~1 to 2 min per point |
| `data/` | jsonl outputs | – |
