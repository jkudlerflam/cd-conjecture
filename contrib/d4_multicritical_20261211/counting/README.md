# counting/: counting obstructions to many gapless channels at fixed d = 4, nearest neighbour

Status: FINAL for this round (Claude Opus 5.5, 2026-12-11, for Sal Pace). Nothing here has had human review. The
adversarial review ([adversary/ATTACK.md](../adversary/ATTACK.md)) has been applied: edits are marked (corrected after adversary, see adversary/ATTACK.md). Microscopic d = 4 everywhere (one 4-state site, translation-invariant Hermitian NN bond h on
C^4 ⊗ C^4) unless a statement says "any d". Tags: [proved] = complete argument here; [numerical] = finite check by a
script here; [heuristic]; [read]/[recalled] as in CONTRIBUTING.md. "New" = not in the sibling
[nogo/README.md](../../d4_nn_unbounded_20261211/nogo/README.md); overlaps are marked.

## Verdict

There is **no plain codimension obstruction** to a growing number N of gapless channels at d = 4: once channels are
protected by translation (distinct, "nonresonant" Fermi momenta, as in the d = 7/8 constructions), the N-channel
Gaussian point has codimension 0 in the symmetric bond space (P3). Codimension counting does bite for every channel
that must be *tuned* gapless: order-parameter (Landau–Ginzburg) channels, band-alignment of separate species, and
pairing channels at inversion-symmetric momenta (P2, S1, G1). For Fermi-type channels the obstruction moves to **band
counting**: exact one-object sectors carry at most 2·rank(B) Fermi points (one site defect over *any* product background:
≤ 6 at d = 4; F1, F2), a perturbatively generated band has at most 2ν Fermi points where ν is the first order at which
it disperses, for a band from a non-degenerate unperturbed object in the weak-coupling limit (H2; 2nν for an n-fold
internal multiplet), and exact abelian modulated charges Σ_j ω^j q_j with one **fixed Hermitian** q freeze a NN chain
unless the modulation is uniform or staggered (M1, M2). Twisted charges Σ_j (g^j q g^{−j})_j are not frozen but are
on-site-gauge-equivalent to uniform ones; that every non-frozen modulated abelian charge is of twisted-uniform or
staggered type is a conjecture (corrected after adversary, see adversary/ATTACK.md). Anomalies/LSM give
only lower bounds (L1). None of this bounds c in general; each statement is for the class named.

## Claim table

| # | Statement (short) | Tag | New? |
|---|---|---|---|
| P1 | Real parameter counts of d = 4 NN bonds by symmetry: 224 physical parameters without symmetry; 37 / 59 / 99 / 81 for U(1) with q = (0,1,2,3)/(0,1,1,2)/(0,1,1,1)/(0,0,1,1); 30 for U(1)²; 23 for U(1)³; 56 Z4 clock; 2 SU(2) spin-3/2; 1 Sp(4); 0 SU(4) (table below). | proved (exact linear algebra, floating-point rank) | new except 37, 30 (nogo C2) |
| P2 | If each channel needs ≥ 1 independent symmetric relevant coupling tuned and the tuning map is a submersion (transversality T), the number of tuned channels is ≤ D_S (≤ 224; ≤ 23 with U(1)³). | proved given T; T heuristic | new |
| P3 | At an N-band free-fermion point with nonresonant momenta and **no inversion and no time reversal** (corrected after adversary, see adversary/ATTACK.md), the zero-momentum operators of dimension ≤ 2 are exactly the 2N chiral densities and N(2N−1)+2N density–density/velocity terms, with or without U(1). With inversion (K_L = −K_R) the same count with U(1) is 3N², the extra N(N−1) being interband Cooper pair hopping; without U(1) N pairing terms (relevant) appear. So translation protects nonresonant channels at codimension 0; the obstruction is not a codimension count. | proved at the free point (enumeration, operators.py); heuristic beyond weak coupling | new |
| P4 | Exact on-site abelian protection has rank ≤ 3 (Cartan of su(4)); any further independently protected channel must use translation (distinct incommensurate momenta). Twisted charges (M1) are a further, harmless loophole: gauge-equivalent to uniform ones (corrected after adversary, see adversary/ATTACK.md). | proved (rank) / heuristic ("must") | new (cf. nogo A3 remark) |
| F1 | One-site-defect sector over a product background of any period p (one-particle sector over a product vacuum for p = 1): ≤ 2(d − 1) = 6 Fermi points for every μ, for every p. The 3×3 (p = 1) Bloch matrix has first harmonics only. | proved + numerical | new |
| F2 | Any exact "one-object" sector with internal label set I moving between neighbouring cells: ≤ 2 rank B ≤ 2|I| Fermi points; for a compact object of length ≤ w over a period-p background, ≤ 2 b d^w (b = cell length ≥ max(w, p)). Growing Fermi number needs growing object size or rank (as in the d = 8 cell bands). | proved (weak bound) | new |
| H1 | Arc lemma: f = A sin(mk+φ) + r with ‖r‖∞ ≤ α|A|, ‖r′‖∞ < √(1−α²) m|A| has exactly 2m simple zeros. The naive condition m|a_m| > Σ_{j≠m} j|a_j| is **false** as a criterion (counterexample cos k + 0.009 cos 100k: 144 zeros of ε′, 14 Fermi points). | proved + numerical | new |
| H2 | Valuation lemma: for an analytic family of bands from a **non-degenerate** unperturbed object with |a_j(ε)| ≤ C(Kε)^j, ν = min_{j≥1} ord a_j, for small ε (ε_0 family-dependent: says nothing about a fixed-coupling member) the number of Fermi points at any μ is ≤ 2ν (2nν for an n-fold internal multiplet) (corrected after adversary, see adversary/ATTACK.md); band width and all velocities are O(ε^ν). So 2m Fermi points need the band flat through order m−1, i.e. m(m−1)/2 complex Taylor conditions unless a selection rule enforces them. | proved given hypotheses; condition count heuristic | new |
| H3 | Sturm–Hurwitz: if harmonics < m vanish identically, ε − a_0 has ≥ 2m zeros. | recalled theorem, numerical check | — |
| M1 | A NN chain (any d) conserving Q_ω = Σ_j ω^j q_j, q one **fixed** on-site Hermitian operator, ω^L = 1, ω ∉ ℝ, L ≥ 3, is (modulo telescoping terms) a sum of bonds commuting with q⊗1 and 1⊗q: every local q_j is conserved. Same for any periodic modulation f(j) q_j other than uniform/staggered. Not covered: twisted charges Σ_j (g^j q g^{−j})_j, e.g. Σ_j (cos θj S^x_j + sin θj S^y_j), conserved by the non-frozen bond (1⊗e^{−iθS^z}) h_0 (1⊗e^{iθS^z}) and gauge-equivalent to a uniform charge (corrected after adversary, see adversary/ATTACK.md). | proved + numerical (L = 3, 4) | new |
| M2 | Charge + dipole conservation (open chain, L ≥ 3) ⇒ same freezing. | proved + numerical | new (standard folklore) |
| S1 | Species route: N gapless species with r ≤ 3 conserved U(1)'s need N − r near-coincidences of band centres to within the band widths, unless a degenerate classical face aligns them at zeroth order. | heuristic | new |
| L1 | Anomaly matching / LSM / Luttinger's theorem give only lower bounds or one linear relation; they cannot bound c from above. | proved (formal) / recalled | partly in lit/SURVEY |
| G1 | LG multicritical series: single field c < 1; N fields c < N; masses of order parameters at different \|Q\| are independent symmetric couplings, so N LG channels cost ≥ (number of ±Q/G classes) tunings. | recalled / proved (elementary) / heuristic | new |

## 1. Codimension counting

### P1. Parameter counts [proved; `param_count.py`, ~100 s]

Real dimension of S-invariant Hermitian bonds ("sym"); after removing the constant and the S-invariant telescoping terms
x⊗1 − 1⊗x ("red"); after the overall positive scale ("norm"); minus the orbit dimension of the connected on-site gauge
group u⊗u with u in the centraliser of S ("gauge", computed as the rank of the tangent vectors i[x⊗1+1⊗x, h] at a random
symmetric h modulo the removed terms); "phys" = norm − gauge.

| symmetry | sym | red | norm | gauge | phys |
|---|---|---|---|---|---|
| none | 256 | 240 | 239 | 15 | **224** |
| U(1) q=(0,1,2,3) [spin-3/2 S^z] | 44 | 40 | 39 | 2 | 37 |
| U(1) q=(0,1,1,2) [two qubits, total S^z] | 70 | 64 | 63 | 4 | 59 |
| U(1) q=(0,1,1,1) [one particle, 3 colours] | 118 | 108 | 107 | 8 | 99 |
| U(1) q=(0,0,1,1) [S^z of one qubit] | 96 | 88 | 87 | 6 | 81 |
| U(1)² (0,1,0,1),(0,0,1,1) | 36 | 32 | 31 | 1 | 30 |
| U(1)³ full Cartan (q Sidon) | 28 | 24 | 23 | 0 | 23 |
| Z4 clock (Z⊗Z) | 64 | 60 | 59 | 3 | 56 |
| Z4 × Z4 (clock and shift) | 16 | 15 | 14 | 0 | 14 |
| SU(2) spin-3/2 | 4 | 3 | 2 | 0 | 2 |
| SU(2) on one qubit of two | 32 | 28 | 27 | 3 | 24 |
| SU(2) × U(1) | 12 | 10 | 9 | 0 | 9 |
| SU(2) × SU(2) spin–orbital | 4 | 3 | 2 | 0 | 2 |
| Sp(4) = Spin(5) on spin-3/2 | 3 | 2 | 1 | 0 | 1 |
| SU(4) | 2 | 1 | 0 | 0 | 0 |

Checks: 256 − 1 − 15 = 240 and 239 − dim PSU(4) = 224 (generic stabiliser trivial); U(1) q=(0,1,2,3) and U(1)² reproduce
nogo C2 (37, 30, adversary N4); SU(2) spin-3/2 = {1, X, X², X³}, Sp(4) = one ratio J_0 : J_2 and SU(4) = {1, P} match
lit/SURVEY §1.1. Discrete symmetries (reflection, time reversal) are not imposed; they halve no dimension count here but
would remove the complex phases. Non-on-site symmetries are not covered.

### P2. What "multicritical with r tunings" can and cannot mean [proved given T; T heuristic]

Let 𝒮 be the normalised, gauge-reduced space of S-symmetric bonds, D_S = dim 𝒮 (table). Suppose a bond h_0 ∈ 𝒮 has an
IR description in which r symmetric relevant couplings g_1, …, g_r must vanish for the gapless point to exist, and
(**T**, transversality) the map h ↦ (g_1(h), …, g_r(h)) from a neighbourhood of h_0 is C¹ with surjective derivative.
Then the critical set near h_0 is a submanifold of codimension r, so r ≤ D_S. Consequence: in a family h_n with N_n
channels each of which needs at least one *independent* tuning, N_n ≤ D_S for all n (≤ 224 without symmetry, ≤ 23
with U(1)³, ≤ 1 with Sp(4)). This is a trivial dimension count; its content is entirely in T. T fails exactly when the
couplings vanish for a structural reason (a symmetry, an exact sector, a degenerate face), i.e. when channels are
*protected*. So the real question is which protections a d = 4 NN chain can have; P3–P4 answer that for Gaussian channels.

### P3. Protected Gaussian channels: translation alone suffices, codimension 0 [proved at the free point; `operators.py`, <1 s]

Setting: a free-fermion (Gaussian) fixed point with N bands and 2N simple Fermi points K_p, fields ψ_p of dimension 1/2,
ψ_p carrying lattice momentum −K_p (charge −1) and ψ_p† carrying +K_p (+1). An operator is allowed iff its momentum is 0
mod 2π (exact translation) and, if U(1) is imposed, its charge is 0. "Nonresonant": all sums ±K_p ± K_q (including
doubles) are distinct mod 2π except for forced coincidences, as in the d = 7/8 constructions. Counting Hermitian
combinations (real dimension) of monomials of dimension 1 (two fields) and 2 (four distinct fields, or X∂Y modulo total
derivatives):

| N | U(1), inversion | U(1), no inversion | no U(1), inversion | no U(1), no inversion |
|---|---|---|---|---|
| dim-1 | 2N | 2N | 4N | 2N |
| dim-2 | 3N² | N(2N−1)+2N | 5,26,63,116,185,270 (N=1..6) | N(2N−1)+2N |

* **No inversion and no time reversal, nonresonant (with or without U(1))** (corrected after adversary, see adversary/ATTACK.md). Time reversal must be
  excluded too: any real bond has E(k) = E(−k), so K_{aR} = −K_{aL} automatically and the Cooper/pairing operators of
  the next bullet return. Under these hypotheses: the only dimension-1 operators are the 2N chiral densities
  ψ_p†ψ_p, which shift Fermi points (φ_p → φ_p + δx) and never open a gap; the dimension-2 ones are density–density and
  velocity terms, i.e. Gaussian deformations (stable for a positive velocity matrix, an open condition). Hence the
  N-channel point is **codimension 0**: no tuning at all, only avoidance of finitely many resonance hypersurfaces
  (those whose vertex operators are relevant). U(1) is not needed: pairing ψ_{aR}ψ_{aL} carries K_{aR}+K_{aL} ≠ 0.
  One pair-sum resonance k_1+k_2 = k_3+k_4 adds 2 operators (36 → 38 at N = 4), each removable by moving off one
  hypersurface.
* **Inversion (or time reversal) symmetric bands**: K_{aR} + K_{aL} = 0 for every a, so all pair sums of opposite
  Fermi points coincide and the N(N−1) interband Cooper (pair-hopping) operators ψ_{aR}†ψ_{aL}†ψ_{bL}ψ_{bR} are allowed
  and marginal. Their fate is decided by signs (BCS-type flow; marginally irrelevant only in a "repulsive" cone, an
  open condition), not by codimension. Without U(1) the N pairing terms ψ_{aR}ψ_{aL} (dimension 1) are allowed and each
  must be tuned: codimension N (2N real), so then P2 applies and N ≤ D_S under T.
* Beyond the free point (Luttinger parameters far from 1) vertex-operator dimensions change; the momentum selection rule
  is unchanged but nonresonance is needed to higher order. [heuristic]

**This answers question 1 of the plan:** the chemical potentials are not tunings (they move Fermi points); with
translation-protected channels there is no growing list of operators to tune, so no codimension obstruction exists.
The operators that *would* need tuning are: pairing (no U(1), with inversion), resonant umklapp/backscattering at
special momenta, LG masses (G1), and band-centre alignment of separate species (S1).

### P4. Budget of exact protections [rank: proved; conclusion heuristic]

Uniform on-site U(1)^k charges are commuting traceless Hermitian 4×4 matrices, so k ≤ 3 (a Cartan subalgebra of su(4)).
Each conserved U(1) can protect one charge channel's vertex operators (forbid e^{iθ}-type terms); beyond k ≤ 3, an
independently protected channel needs a selection rule from translation, i.e. its own incommensurate momentum: the
closure of {T^n} acting on N channels with momenta k_a is a subtorus of dimension rank_ℚ(k_1, …, k_N, π) − 1, which is N
for ℚ-independent momenta (Kronecker). So a growing N at fixed d = 4 must be Fermi-type (momentum-protected) channels
with distinct Fermi momenta. Non-abelian and non-on-site (e.g. modulated, M1) protections are the remaining
loopholes; M1 closes the modulated abelian ones with a fixed Hermitian q. Twisted charges Σ_j (g^j q g^{−j})_j escape
M1 but are mapped to uniform charges by the on-site gauge twist U = Π_j g_j^j, so they add no protection beyond the
rank-3 budget (harmless loophole) (corrected after adversary, see adversary/ATTACK.md).

## 2. Fermi-point counting

### F1. One site defect over any product background [proved; numerical check `fermi_rank.py`, ~16 s]

Hypotheses: a product state |b_1 b_2 … b_p⟩^{⊗L/p} is an eigenstate, and the span of states with one site j changed to
a ≠ b_j (3 choices at d = 4) is H-invariant. (For p = 1 this is the exact one-particle sector over a product vacuum: h|00⟩
= e|00⟩ and span{|a0⟩, |0a⟩} invariant; then h|_{V1} = [[P, Q], [Q†, R]] and the Bloch matrix is
E(k) = (L−2)e + P + R + Q e^{ik} + Q† e^{−ik}, first harmonics only.)

Claim: for every p and μ, the number of Fermi points (zeros on the circle of the band functions minus μ, simple
crossings) is ≤ 2 rank B ≤ 2(d − 1) = 6.

Proof. Block p sites. The sector has basis |x, (s, a)⟩ (cell x, position s in the cell, defect flavour a ≠ b_s),
|I| = 3p. A NN bond moves the defect by at most one site, so the cell Bloch matrix is H(z) = A + zB + z^{-1}B†, z = e^{iK},
and B (cell x+1 → cell x) is nonzero only between s = p and s = 1: a 3×3 block, rank B ≤ 3. As in nogo Theorem B,
det(A − μ + zB + z^{-1}B†) is multilinear in columns, so its Laurent exponents lie in [−rank B, rank B]; z^{rank B}·det is
a polynomial of degree ≤ 2 rank B. If it vanishes identically there is a flat band at μ (excluded); otherwise it has
≤ 2 rank B ≤ 6 roots on |z| = 1. By Rellich the bands are analytic branches λ_j(K) with det = Π_j(λ_j − μ), and each
simple crossing is a root. ∎

Check: many-body ring L = 6 with random such bond: zero leakage out of the sector, spectrum = Bloch spectrum to 3e−15.
Random + hill-climbed supercells p = 1, 2, 3, 5, 8: max 6, 6, 4, 4, 4 Fermi points (bound 6; 6 is attained by three
decoupled cos k bands). Control with full-rank B: 6, 8, 8, 10, 14 (grows with p).

So the exact one-particle physics of a d = 4 NN chain never has more than 3 Fermi pairs, whatever **product** background
it moves in (corrected after adversary, see adversary/ATTACK.md) (entangled/MPS backgrounds and defects that are not single-site are outside F1; F2 covers only
compact objects over product backgrounds; for p > 1 invariance of the one-defect span is a genuine extra hypothesis), and a dilute gas of such particles has c ≤ 3 in the free-fermion counting [heuristic for the interacting
identification]. Classical NN d = 4 crystals have period ≤ 4 anyway (minimum-mean cycles are simple cycles of K4°, nogo A1);
F1 shows the period is irrelevant for one-site defects.

### F2. General exact one-object sectors [proved; weak]

If an H-invariant sector has an orthonormal basis |x, α⟩ (cell x, α ∈ I) with H|x,α⟩ ∈ span{|x′,β⟩ : |x′ − x| ≤ 1}
and cell translation x → x+1, the same determinant argument gives ≤ 2 rank B ≤ 2|I| Fermi points. For an exactly
compact object (support length ≤ w) over a period-p product background, choose cells of length b ≥ max(w, p) (multiple of
p) and label by the cell of the left end; one bond moves the left end by < w ≤ b, so hops are between neighbouring cells
and |I| ≤ b·d^w: ≤ 2b·4^w Fermi points. Growing Fermi number in an exact sector therefore needs a growing object
(internal space at a cut ≥ number of Fermi pairs), which is what the d = 8 cell bands do (n × n carrier transfer of rank
n, [read] from d8_arbitrary_chirality_20261207/analytic.md). Exact n-particle *non-compact* bound states are not covered
(their bands are eigenvalue branches of infinite matrices); H2 covers them perturbatively.

### H1. Arc lemma, and the naive criterion is wrong [proved; `harmonic.py`, ~30 s]

The criterion proposed in the plan, "|m a_m| > Σ_{j≠m} j|a_j| ⇒ ε′ has exactly 2m zeros", is **false**:
ε = cos k + 0.009 cos 100k satisfies it (0.9 < 1) but ε′ has 144 zeros and ε − μ has up to 14 (near the band top). A
sup-norm bound on the remainder does not control oscillations; one needs control of its derivative where the main
term is small:

**Lemma H1.** f(k) = A sin(mk + φ) + r(k), with ‖r‖∞ ≤ α|A| and ‖r′‖∞ < √(1−α²)·m|A| for some α ∈ (0,1). Then f has
exactly 2m zeros on the circle, all simple. Proof: outside the 2m arcs where |sin(mk+φ)| ≤ α, |f| ≥ |A|(|sin| − α) > 0
except on the boundary where |A sin| = α|A| ≥ |r| with the sign of A sin at the two ends of each arc opposite; inside each
arc |cos(mk+φ)| ≥ √(1−α²), so |f′| ≥ m|A|√(1−α²) − ‖r′‖ > 0: f is strictly monotone, one simple zero per arc. ∎
Applied to f = ε′ (amplitudes j a_j, with ‖r″‖ involving Σ j²|a_j|): if Σ_{j≠m} j|a_j| ≤ α m|a_m| and
Σ_{j≠m} j²|a_j| < √(1−α²) m²|a_m|, then ε′ has exactly 2m zeros and ε − μ has ≤ 2m zeros for every μ (Rolle on the
circle); applied to f = ε − μ it gives exactly 2m when |a_0 − μ| + Σ_{j≠0,m}|a_j| ≤ α|a_m| and Σ_{j≠m} j|a_j| < √(1−α²) m|a_m|.
300 random cases: 0 failures.

### H2. Valuation lemma: Fermi points need flatness [proved given the hypotheses; `harmonic.py`]

Hypotheses: a band ε(k; ε) = Σ_j a_j(ε) cos(jk + φ_j(ε)) (equivalently complex Fourier amplitudes) with each a_j analytic
at ε = 0 and the locality bound |a_j(ε)| ≤ C (Kε)^j ("a hop of range j first appears at order j", true when the
unperturbed object is **non-degenerate** and each application of the perturbation moves it by at most one site; for an
exact one-particle sector a_j = 0 for j ≥ 2). (corrected after adversary, see adversary/ATTACK.md): the bound fails for an object with an n-fold internal
multiplet split at the same order as it hops. One eigenvalue branch of H(k) = ε(A + Be^{ik} + h.c.) (n × n, NN hop,
ν = 1) has up to 2n Fermi points (4 for n = 2, 6 for n = 3; `../adversary/h2_multiplet.py`). For such objects replace
2ν by 2nν below (what F2's rank bound gives); consequences (i)–(iii) hold only for non-degenerate objects. Let ν = min_{j≥1} ord_ε a_j and g(k) = lim ε^{−ν}(ε(k) − a_0) (a nonconstant trig polynomial of degree D ≤ ν).

**Lemma H2.** For all small ε, #zeros of ε − μ (any μ) ≤ #zeros of ∂_k ε ≤ 2D ≤ 2ν, and max_k|∂_k ε| = O(ε^ν).
Scope (corrected after adversary, see adversary/ATTACK.md): "small ε" means ε < ε_0(C, K), which is family-dependent, so H2 constrains weak-coupling
limits only and says nothing about a fixed-coupling member (e.g. a_1 = ε, a_3 = −Cε³ with Cε² > 1/9 has 6 Fermi
points at ν = 1).
Proof: ε^{−ν}∂_k ε → g′ uniformly on the strip |Im k| ≤ 1 (the tail Σ_{j>ν} C(Kε)^j e^j ε^{−ν} → 0, and every a_j with
ord > ν contributes o(1)). g′ ≢ 0 and, with z = e^{ik}, z^D g′ is a polynomial of degree 2D, so g′ has ≤ 2D zeros in the
annulus counted with multiplicity. By Hurwitz's theorem, for small ε ∂_k ε has the same number of zeros as g′ in a
slightly smaller strip, hence ≤ 2D real zeros; Rolle on the circle gives the first inequality. ∎

Consequences. (i) Untuned (ν = 1): ≤ 1 Fermi pair per band at weak coupling (numerics: 2 for ε ≤ 0.1). (ii) m Fermi pairs
from one band need ν ≥ m: for each j < m the Taylor coefficients of a_j at orders j, …, m−1 must vanish,
Σ_{j<m}(m − j) = m(m−1)/2 complex conditions (real ones with inversion and time reversal), plus an open condition on g.
(iii) Then band width and all Fermi velocities are O(ε^m): many Fermi pairs from one perturbative band come with
small velocities, consistent with (not a proof of) a bounded velocity-weighted A = Σ c_a v_a (nogo C3). Numerics
(random families with the low orders tuned away): ν = 2 → 4, ν = 4 → 8 Fermi points, ν = 3, 5 → 2, 4–6 (≤ 2ν; equality
needs g to oscillate 2ν times). [The m(m−1)/2 count presumes the conditions are independent; heuristic.]

### H3. Sturm–Hurwitz [recalled; 200 random checks, 0 violations]

If a_j = 0 for 1 ≤ j < m, then ε − a_0 has ≥ 2m zeros. So an exact selection rule removing all hops of range < m would
give ≥ m Fermi pairs at μ = a_0 robustly. M1 rules out the abelian modulated selection rules with a fixed Hermitian q
that would do this (twisted charges are gauge-equivalent to uniform ones) (corrected after adversary, see adversary/ATTACK.md).

### M1/M2. Modulated and dipole charges freeze a NN chain [proved; `modulated.py`, ~6 min]

**Theorem M1 (any d).** Let L ≥ 3, ω^L = 1, ω ∉ ℝ, q an on-site Hermitian operator, and H = Σ_i h_{i,i+1} on a ring with
[H, Q_ω] = 0, Q_ω = Σ_j ω^j q_j. Then h = h_0 + (x⊗1 − 1⊗x) with [h_0, q⊗1] = [h_0, 1⊗q] = 0: every q_j is
separately conserved (for nondegenerate q the chain is classical).

Proof. (a) Lemma: if Σ_i ω^i C_{i,i+1} = 0 with ω^L = 1, ω ≠ 1, L ≥ 3, then C = a⊗1 − ω 1⊗a + c·1. Expand C in
e_α⊗e_β (e_0 = 1, others traceless): products with α, β ≥ 1 have unique support, so vanish; the one-site parts give
Σ_j e_α(j)(ω^j c_{α0} + ω^{j−1} c_{0α}) = 0, so c_{0α} = −ω c_{α0}. (b) [H, Q_ω] = Σ_i ω^i [h, q⊗1 + ω1⊗q]_{i,i+1}, so
[h, q⊗1 + ω1⊗q] = a⊗1 − ω1⊗a + c. H Hermitian ⇒ Q_ω† = Q_{ω̄} is also conserved; subtracting the two equations
(ω ≠ ω̄) gives [h, 1⊗q] = x⊗1 + 1⊗y + κ. Partial trace over site 2 kills the left side (tr_2[h, 1⊗q] = 0), forcing
x ∝ 1, so [h, 1⊗q] = 1⊗y′; likewise [h, q⊗1] = x′⊗1. (c) Decompose h under the commuting superoperators ad_{q⊗1},
ad_{1⊗q}: components with eigenvalue λ ≠ 0 for ad_{q⊗1} equal (x′⊗1)-components/(−λ), so they are u⊗1 with u
off-diagonal w.r.t. q; similarly v on site 2; hence h = h_0 + u⊗1 + 1⊗v. (d) Then [H, Q_ω] = Σ_j ω^j [u + v, q]_j
= 0 forces [u + v, q] = 0, but u + v is off-diagonal w.r.t. q, so u + v = 0 and u⊗1 + 1⊗v = u⊗1 − 1⊗u is telescoping. ∎

Corollaries. (i) Translation maps conserved charges to conserved charges, so a conserved Σ_j f(j) q_j with f periodic
has each Fourier component conserved; any f other than uniform (ω = 1) or staggered (ω = −1) freezes q.
(ii) **M2**: on an open chain (L ≥ 3), Σ_j q_j and Σ_j j q_j both conserved ⇒ [h, q⊗1+1⊗q] = 0 (lemma with ω = 1,
open boundaries leave no telescoping freedom) and then Σ_i [h, 1⊗q]_{i,i+1} = 0 ⇒ [h, 1⊗q] = 0 = [h, q⊗1]. ∎
(iii) A staggered charge (ω = −1, e.g. the pair-flip class, adversary N2) allows only even hops for objects that carry
it: harmonics even, at most a factor 2 in the Fermi count. (iv) Discrete modulated symmetries Π_j u^{a_j} behave the same
way whenever the pairs (a_i, a_{i+1}) generate more than the diagonal or antidiagonal subgroup (then some u^c is
conserved site by site) [proved sketch, not run].

Numerical check (solution space of [H, Q] = 0 over all 256 real bond parameters, compared with C(q) + telescoping +
constant): q generic Hermitian: 28 = 28 at L = 3 (ω = e^{2πi/3}) and L = 4 (ω = i); controls ω = ±1 give 40; open chain
with charge + dipole: 16 = dim C(q) (charge only: 28). q = diag(0,0,1,1): 72 = 72 (controls 104; dipole 64 = dim C(q),
charge only 96). q = diag(0,1,2,3): 28 = 28 (controls 56; dipole 16 = dim C(q), charge only 44). Full output in `modulated.out`.

**Scope (corrected after adversary, see adversary/ATTACK.md).** The theorem is for one fixed Hermitian q. It does not cover modulated charges whose
on-site operator rotates with j. Counterexample class (not frozen): Q = Σ_j (g^j q g^{−j})_j, e.g.
Q = Σ_j (cos θj S^x_j + sin θj S^y_j) (Hermitian, abelian, non-uniform; equivalently Re Σ_j ω^j S^−_j with
non-Hermitian q = S^−), conserved by the translation-invariant NN bond h = (1⊗e^{−iθS^z}) h_0 (1⊗e^{iθS^z}) for any
S^z-symmetric h_0 conserving total S^x (spin-3/2 Heisenberg, Sp(4) P + K/3), with [H, S^x_0] ≠ 0
(`../adversary/modcharge.py`, [H, Q] ~ 1e−15 at L = 3, 4, 5). The on-site gauge twist U = Π_j g_j^j maps such a Q to a
uniform charge, preserving NN-ness and translation invariance when [h, g⊗g] = 0 (momenta shift by the twist).
Conjecture [heuristic]: every non-frozen modulated abelian charge is of twisted-uniform or staggered type.

So **no exact abelian modulated selection rule with a fixed Hermitian on-site q can make the short-range hops vanish
identically in a non-frozen NN chain**, and twisted charges reduce to uniform ones by a gauge twist; harmonic suppression must come from energetics (perturbative flatness, H2) or from exact sectors with large
internal space (F2).

### S1. Species alignment [heuristic]

If the channels are N distinct species (bound states, strings) with band centres E_s, widths W_s and charges
q_s ∈ ℤ^r under the r ≤ 3 conserved U(1)'s, all N are partially filled only if |E_s − q_s·μ| < W_s/2 for one common
μ ∈ ℝ^r: N approximate equations in r unknowns, i.e. N − r near-coincidences of band centres to accuracy W_s (often
exponentially small in the species size). Under transversality this is ≤ D_S (P2), unless the centres are *structurally*
affine in q_s. The natural structural source is an extensively degenerate classical face (all H-words degenerate at zeroth
order, nogo A1–A2); then the question becomes the perturbative one of nogo D1, where no counting obstruction is known.
A single band with many Fermi points (the d = 8 route) has no alignment problem, but needs H2's flatness or F2's rank.

## 3. LSM and anomalies (L1)

[proved, formal] Anomaly matching (including LSM, i.e. the mixed anomaly of the on-site projective symmetry with
translation) is additive under stacking and trivial for a theory with no anomaly. If a unitary CFT T matches the anomaly
of the lattice symmetry (G, translation), so does T ⊗ T′ for every unitary CFT T′ on which G and translation act
anomaly-free (e.g. T′ = any number of extra decoupled compact bosons or Ising copies with trivial symmetry action). So
anomaly constraints are invariant under c → c + c(T′) and **cannot give an upper bound on c**; e.g. anything matched by
SU(4)_1 (c = 3) is matched by SU(4)_1 ⊕ (any anomaly-free CFT). They give lower bounds: LSM forbids a unique gapped
ground state, and with SU(4) symmetry and the conformal-embedding assumptions of Yao–Hsieh–Oshikawa (1805.06885)
c ≥ 3 [recalled via lit/SURVEY §2]. Whether the extra T′ can be realised with the same d is exactly the open question,
on which anomalies are silent. Luttinger's theorem in its Oshikawa form (filling ν: Σ_a q_a (k_{aR} − k_{aL})/2π ≡ ν mod 1)
[recalled] imposes one linear relation on the Fermi momenta: it forces one resonance whose umklapp operator has scaling
dimension growing with the denominator of ν, and does not bound N.

## 4. Landau–Ginzburg multicritical series (G1)

* Single order parameter: the Z2 LG series φ^{2(m−1)} flows to the unitary minimal models M(m+1, m),
  c = 1 − 6/(m(m+1)) < 1, with m − 2 even relevant operators (codimension m − 2 within Z2 symmetry) [recalled,
  Zamolodchikov 1986]. A-series RSOS/blockade realisations exist already at d = 2 [recalled]. So the single-field series
  never exceeds c = 1, and under T its order is bounded by D_S + 2.
* N real fields: the UV is N free (non-compact) bosons with c = N; by Zamolodchikov's c-theorem every unitary fixed point
  reached from it has c < N [recalled; the LG ↔ CFT identification is heuristic]. Hence c is bounded by the number of
  real order-parameter components that are simultaneously critical.
* [proved, elementary] Lattice symmetries (translation, reflection, on-site G ⊂ PU(4)) map an order-parameter field at
  wavevector Q only to fields at ±Q; the mass |φ_Q|² is translation-invariant for every Q. So the mass couplings of fields
  in different (±Q, G-irrep) classes are independent symmetric relevant couplings, and N such classes cost N tunings:
  under T, N ≤ D_S. Translation cannot tie masses at different |Q| (unlike Fermi-type channels, where translation
  *protects*).
* What a d = 4 site can host [heuristic]: single-site order parameters live in the 15 real traceless operators (adjoint of
  SU(4)); larger multiplets need multi-site composites. More on-site symmetry enlarges multiplets but shrinks D_S
  (Sp(4): 1, SU(4): 0 tunable parameters), so the LG route gives no growing family unless a non-abelian symmetry ties
  arbitrarily large composite multiplets to one mass. We found no mechanism for that.

## What would break these claims

* P2, S1, G1: transversality T fails for a structural reason not listed (hidden symmetry, integrability, exact sector).
* P3: strong-coupling Luttinger points where vertex operators of high order become relevant (nonresonance needed at
  higher order); emergent inversion at low energy (then the Cooper channel returns).
* P4: a non-abelian or non-on-site symmetry protecting many channels at d = 4 (e.g. a non-invertible or MPO symmetry).
* F1/F2: nothing within the hypotheses; they say nothing about non-exact or many-body (non one-object) channels.
* H2: violations of the locality bound (objects that move far in one step, or degenerate internal multiplets, which
  give up to 2nν), non-analytic families, or couplings outside the family-dependent small-ε range (corrected after adversary, see adversary/ATTACK.md).
* M1: L < 3 or ω ∈ {±1} (as stated); on-site operators that rotate with j (twisted charges, which are not frozen;
  see the scope note) (corrected after adversary, see adversary/ATTACK.md); non-abelian modulated symmetries are not covered.

## Files and runtimes

* `param_count.py` (~100 s): table P1.
* `fermi_rank.py` (~16 s): F1 many-body check, supercell bound, full-rank control.
* `harmonic.py` (~30 s): H1 counterexample and lemma test, H2 families, H3 Sturm–Hurwitz.
* `modulated.py` (~6 min; output in `modulated.out`): M1/M2 solution-space dimensions.
* `operators.py` (<1 s): P3 operator counts.
