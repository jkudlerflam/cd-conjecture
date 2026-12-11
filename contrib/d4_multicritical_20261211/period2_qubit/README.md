# period2_qubit: period-2 nearest-neighbour qubit chains and c > 3/2

Status: final for this round, negative. Claude Opus 5.5, 2026-12-11, for Sal Pace. Nothing here has had human review. Adversary round 2 corrections
(R2, R4, R4b, R5, R6, R7) are applied and marked; see [adversary/ATTACK.md](../adversary/ATTACK.md).
Tags: [proved], [numerical], [heuristic], [read], [recalled], as in CONTRIBUTING.md. c is the Virasoro central charge of
the assumed IR CFT. "c_free" is the count of gapless Bogoliubov modes in a quadratic effective model (zeros/4). It
is not c of the interacting chain.

## Why

By zigzag decoupling (`../constructions_wires/README.md`, W2), a period-2 d = 2 NN chain with c > 3/2 gives a
translation-invariant d = 4 NN chain with c > 3. Bonds: h_o on (2m−1, 2m), h_e on (2m, 2m+1), qubits.

## Verdict

I found no period-2 qubit point with c > 3/2. Within the two-valley mechanism, the extra freedom of period 2 is
neutral at best and usually harmful, when compared at a matched direct/NNN hop ratio (R4b). Period 2 halves the Brillouin zone, so a charge-2 (pairing) term at zero crystal
momentum becomes allowed. The uniform candidate avoids this term only through translation by one site. Generic real period-2
deformations (off the D = 0 hypersurface p_o d_e J_e = −p_e d_o J_o of R4) gap the effective free model completely (corrected after adversary round 2, see adversary/ATTACK.md).
**Best bond: the uniform candidate itself** (period 2 trivial), or a point on the codimension-1 D = 0 hypersurface of R4,
whose J-modulated part (J_o ≠ J_e) is the remaining period-2 lead (DMRG not run) (corrected after adversary round 2, see adversary/ATTACK.md). No period-2 point gets an interacting c estimate here.

| # | Claim | Tag |
|---|---|---|
| R1 | **U(1), one-object sector.** Any U(1) (ΣZ-conserving) NN qubit chain with period-2 couplings has a one-particle Bloch matrix [[ε_A, t_o + t_e e^{−iK}], [c.c., ε_B]]. Its bands ε̄ ± sqrt(Δ² + \|t_o + t_e e^{iK}\|²) have one well each and do not overlap. So the dilute U(1) gas over a product vacuum has 2 Fermi points at every μ (c ≤ 1 by mode counting), at every period-2 choice. | proved (elementary) |
| R2 | **U(1) chains are stoquastic.** On open chains, every U(1) NN qubit chain of any period becomes sign-free under a diagonal on-site gauge (hops −\|t\|; ZZ and Z diagonal). Ground states of all objects (particles, bound pairs) therefore sit at zero gauge momentum, so pair–single conversion ψ_p†ψ_sψ_s is always momentum-resonant. A single-plus-pair two-species mixture (period-2 attraction on odd bonds only, which caps clusters at pairs) is then expected to lock one mode. **Correction (corrected after adversary round 2, see adversary/ATTACK.md):** on rings the gauge is sign-free only at zero total flux Π_b(−t_b/\|t_b\|) = 1 (otherwise the ground-state momentum shifts by Φ/L, harmless as L → ∞). Perron–Frobenius fixes only the global minimum of each object's band; it does not make composite-object bands single-well. "U(1) routes look closed" is a [heuristic], not a consequence of stoquasticity. | stoquasticity proved (open chains; rings at zero flux); "U(1) routes closed" heuristic |
| R3 | **Mode counting at second order (parity only).** Near blockade (h_j = J_left + J_right + detuning), second-order Schrieffer–Wolff (SW) gives a period-2 quadratic model with rung hops (first order) and same-sublattice NNN hops and pairings (second order). det(H(K) − μ) is a degree-2 trigonometric polynomial, so there are ≤ 4 normal Fermi points, i.e. ≤ 2 Fermi pairs. Idea (a), "two sublattice bands × two valleys = 4 Fermi pairs", is impossible at this order. The ceiling is c = 2. | proved for the effective quadratic model |
| R4 | **Zero-momentum pairing (corrected after adversary round 2, see adversary/ATTACK.md).** The SW pairing (on c†_j c†_{j+2}) comes from two paths: pair on odd bond + hop on even bond, and pair on even bond + hop on odd bond. The adversary's independent second-order PT (`../adversary/r2_sw_period2.py`) gives exactly D_AA = −[p̄_o d_e/J_o + p̄_e d̄_o/J_e]/4, D_BB = −[p̄_e d_o/J_e + p̄_o d̄_e/J_o]/4 (pair energy 4J_b on the bond holding the pair). For real couplings D = 0 ⇔ **p_o d_e J_e = −p_e d_o J_o**, a codimension-1 hypersurface in (d_o, d_e, p_o, p_e, J_o, J_e). The earlier "only on the uniform line and the r-surface d_e/d_o = −p_e/p_o" was wrong: the r-surface is the J_o = J_e slice, and the uniform-line cancellation (d_o = d_e, p_e = −p_o) needs J_o = J_e (J_e = 1.2 there gives D = −0.0078). Counterexample to the old "any other choice gives D ≠ 0": J_e = 1.2, d_e = d_o/1.2, p_e = −1 gives D = 0 to machine precision (with t_BA ≠ t_AB). Off this hypersurface, real (time-reversal-even) deformations pair k with −k at the Fermi points. | numerical (exact SW extraction, `sw2.py`); D formula confirmed by adversary's own PT |
| R5 | **Generic real period-2 deformations (off the D = 0 hypersurface of R4) of the candidate gap the free model (corrected after adversary round 2, see adversary/ATTACK.md).** δ = 3/16, J = 1. At p_e = −0.9 (or d_e = 0.15), c_free = 0 at every μ tested in the lower 60% of the band, with BdG gap 1e−3 to 6e−3, against effective hops 0.11 to 0.19. The undeformed line has c_free = 2 over 32% of that window. At L ≈ v/gap ≈ 50 to 200 sites this is a fully gapped free model. | numerical (effective model); for the full chain heuristic |
| R6 | **Chirality restores c_free = 2 but does not enlarge the window.** With flux θ = arg(d_o d_e) ≠ 0, Fermi points stop pairing up as (k, −k), and c_free = 2 windows reappear. They are narrower for period 2 (p_e = −0.8: 10%, 6%, 0% of the window at θ = 0.3, 0.6, 1.0) than for the uniform-ratio chain at the same θ (23%, 16%, 6%). Caveat (corrected after adversary round 2, see adversary/ATTACK.md): the window fraction is set mainly by the direct/NNN hop ratio (R4b), so this comparison at fixed δ is confounded and should be redone at a matched t_AB/t_AA ratio. | numerical (effective model) |
| R7 | **Free-fermion bound (corrected after adversary round 2, see adversary/ATTACK.md).** A period-2 NN Majorana chain has c ≤ 1 (the d4_multicritical rank bound; recalled there). The general period-2 XYZ chain maps to a **generalised, asymmetric, non-self-dual Ashkin–Teller model**: two TFIMs with different Ising ratios (J^y_e/J^x_o and J^x_e/J^y_o) coupled by λ_o (field·field) + λ_e (bond·bond), λ_o = J^z_o ≠ λ_e = J^z_e. It equals the standard (Kohmoto–den Nijs–Kadanoff) AT only on a submanifold, so "c ≤ 1 on its critical line" for the generic case is [recalled]/[heuristic], not covered by the AT result. | proved (operator algebra: X_{2m−1}X_{2m} and Y_{2m}Y_{2m+1} generate one TFIM, and the commutant contains Y_{2m−1}Y_{2m}, X_{2m}X_{2m+1}, a second TFIM) / c ≤ 1 recalled (standard AT only), heuristic for the generalised model |
| R4b | On the r-slice d_e/d_o = −p_e/p_o = r (J_o = J_e) of the D = 0 surface, the c_free = 2 window shrinks monotonically away from the uniform line r = 1: 0.32, 0.13, 0.03 at r = 1, 0.8, 0.6. **Correction (corrected after adversary round 2, see adversary/ATTACK.md):** this holds only on the r-slice. On the J-modulated part of the D = 0 surface (δ_o = 3/16) the adversary finds windows 0.44 (J_e = 1.5, p_e = −1.6), 0.52 (J_e = 2, p_e = −2) and 0.57 (J_e = 2.5, p_e = −2.5, d_e = δ), against 0.34 for the uniform candidate. The window fraction is not a robustness measure: it is set mainly by the direct/NNN hop ratio, and the uniform chain itself gives 0.48, 0.60, 0.74, 0.87 at δ = 0.15, 0.125, 0.10, 0.08. The large period-2 windows raise p²/J on one bond, which acts like lowering δ. At a matched t_AB/t_AA ratio no period-2 point beats the uniform family, so the negative verdict survives, but fixed-δ comparisons are confounded. | numerical (effective model; adversary's `r2_scan_D0.py`, `r2_cfree_window.py`) |
| R8 | Microscopic iDMRG comparison (uniform vs p_e = −0.9 at retuned h): **inconclusive**. The retuned h lands at different densities (Z = 0.46 vs 0.16 to 0.20), and χ ≤ 32 to 64 is far below what the candidate needs (χ ≥ 256; see the d2 contrib). This is not evidence either way. | numerical, inconclusive |

## Mechanism (R4 to R6)

Rot frame, as in `contrib/d2_xy_yx_chirality_imps_20261118` [read]:
h_b = d_b(σ⁺σ⁻ + h.c.) + p_b(σ⁺σ⁺ + h.c.) + J_b ZZ, plus −h Σ Z. The uniform candidate is d = 3/16, p_o = +1,
p_e = −1, J = 1, h = 1.783. Its second-order dilute model has t_AB = 0.1875 (direct), t_AA = 0.125 (via a virtual
adjacent pair) and self-energy 0.75, and D = 0 exactly. The charge-2 terms only appear at crystal momentum π, so with
translation by one site they are non-resonant, and the leading number-changing danger is the quartet (consistent with
`contrib/quartet_lock_bound_20261125` [read in README]). A period-2 chain identifies momentum π with 0. Generic
period-2 couplings then produce D ≠ 0 at zero momentum. With an inversion-symmetric band this pairs each Fermi point
with its mirror image and opens a BCS-like gap in every channel. Only a fine-tuned surface (R4) or explicit chirality
(R6) avoids it, and neither improves on what the uniform family already has at a matched direct/NNN hop ratio (corrected after adversary round 2, see adversary/ATTACK.md).

Possible bond, not run with DMRG (the D = 0 surface, real, rot frame): d_o = 3/16, d_e = 0.15, p_o = 1, p_e = −0.8,
J_o = J_e = 1, h near blockade to be tuned. c_free = 2 windows on the r-slice of this surface shrink as it leaves the uniform line: 32%, 13% and 3% of the lower 60% of the
band at r = 1, 0.8 and 0.6, and r = 0.6 has a gapped stretch (`runs/d0_surface.log`). On the J-modulated part of the
surface (J_o ≠ J_e, R4) windows reach 0.44 to 0.57, but mainly because the hop ratio changes (R4b) (corrected after adversary round 2, see adversary/ATTACK.md). That
J-modulated D = 0 surface is the remaining period-2 lead; DMRG was not run on it. D = 0 holds only at second
order. Higher orders, and the momentum-0 quartet that period 2 also makes available, are unprotected. The surface
(p_o d_e J_e = −p_e d_o J_o) has codimension 1 in real coupling space, so it is not a robust region.

## Most serious objection to this negative

Everything in R3 to R6 is at the level of a quadratic second-order effective model. The real candidate's density is
not small (⟨Z⟩ ≈ 0.2 to 0.46 in the iDMRG runs) and is strongly interacting (NN exclusion, K_s ≈ 1.8). Interactions
renormalise the pairing dimension (x ≈ 1/(2K) for e^{2iθ}-type terms). The zero-momentum pairing is then very likely
relevant, but I have not measured it. An interaction-driven c = 2 in a period-2 chain through a different mechanism
(not two valleys) is not excluded.

## Files and runtimes (4 cores)

| file | what | runtime |
|---|---|---|
| `sw2.py` | exact second-order SW on an open 8 to 10 site chain; bulk quadratic coefficients; Bloch/BdG matrices | 5 to 10 s per point |
| `t1.py` | coefficient table for R4 (six bonds) | 30 s |
| `bdg_scan.py` | normal Fermi points, BdG gap and c_free at three μ (R5) | 30 s |
| `chiral_scan.py` | c_free along the lower 60% of the band, real vs chiral, uniform vs period 2 (R5, R6); output `runs/chiral_scan.log` | 3 min |
| `d0_surface.py` | c_free on the D = 0 surface vs r; output `runs/d0_surface.log` | 2 min |
| `idmrg_p2.py` | TeNPy iDMRG for the period-2 chain (R8); logs in `runs/` | χ = 32: 90 s; χ = 64 did not finish in 15 min and was stopped |
