# resonant_r5/chainbound: does the operator Schmidt rank of the bond bound c?

Status: FINAL (Claude Opus 5.5 for Sal Pace, 2026-12-11). Adversary objections CB0–CB3 and top item 1 of
[../adversary/ATTACK.md](../adversary/ATTACK.md) are answered in §6 and applied in the text. Nothing here has had human review.
Tags: [proved] = argument given here; [numerical] = finite computation, script named; [heuristic] = not controlled;
[read] = taken from a project file, not re-derived; [recalled] = literature from memory.

## Verdict

**The operator Schmidt rank (OSR) alone does not bound c. For effective models this is exact: connected rank 1
already reaches every NN bond at second order. For literal chains it holds at tuned points [heuristic].** For every m and every Hermitian NN bond h_t on C^m (in particular the
SU(m) swap, c = m − 1), there is a chain on C^n, n ≤ m + 2(m − 1)(m² − 1), with bond
h = λ A⊗B + H₀⊗1 (connected OSR r_× = 1, total OSR 2) whose exact second-order effective Hamiltonian on the low
space is λ² Σ_j h_t(j, j+1), with no three-site terms and no third-order terms (§3) [proved; exact ED check].
For the literal chain, c = m − 1 needs the O(λ²)-relative corrections tuned away. These are the (m² − 1)² marginal
current–current couplings and m² − 1 uniform fields, so the codimension is ~m⁴. The construction has exactly that
many free parameters (the target K and the counterterm c_L) and an invertible leading-order map onto them, so tuned
points should exist [heuristic, tuned]. No symmetry can lower the codimension: an r_× = 1 bond has at most a Z₂
global symmetry beyond local ones (adversary lemma CB3) [read, re-derived §3.2]. **Open:** c ≤ f(r_×) for chains whose
criticality is symmetry-protected or generic (untuned). Independently, the project's
own fixed-d₀ = 4464 family (c = n + 1 for every n, conditional) has r_× ≤ d₀² − 1 for every member [read], and the
adversary's Blume–Capel tricritical point has r_× = 1, c = 7/10 [read, ATTACK.md PC2].

**Where OSR does bound c.** Quadratic fermion chains (any number of orbitals, any on-site part, and any on-site
unitary conjugate): r_× = rank of the inter-site Majorana coupling, and c ≤ r_×/2, sharp for every r_× (§2) [proved].

**Consequence for d = 4 label mechanisms (§4).** The window lemma (connected OSR of an order-k effective label bond
≤ (R − 1)·16^{R/2}, R ≤ 3k + 1) bounds c of the label chain at fixed order only inside classes where c ≤ f(r) holds,
for example a label chain that is a quadratic fermion chain in label modes: c_label ≤ (R − 1)·16^{R/2}/2 [proved for
the effective model]. For a general label chain the window lemma gives **no** bound on c: §3 shows that a bounded-rank
label contact can generate any label chain one order later. Open item 2 of round 4 cannot be closed by an OSR
argument. It is the c-boundedness question again, posed for the effective label chain.

| # | Statement | Status | Where |
|---|---|---|---|
| 1 | OSR bookkeeping (r_full, r_×, r_min) for 14 standard chains; c ≤ r_×/2 in all of them, with equality for free fermions and Hubbard metals | [numerical] OSR + [recalled] c | §1, `osr.py` |
| 2 | Quadratic Majorana chains: r_× = rank M and c = N_cross/4 ≤ rank M/2 = r_×/2, sharp for every r_× | [proved] + [numerical] check | §2, `ff_osr.py` |
| 3 | Rank-one second-order universality: any NN bond on C^m is λ² × the second-order effective bond of a chain with r_× = 1 | [proved] + [numerical] exact 2- and 3-site H_eff for m = 2, 3 | §3.1, `rank1_universal.py` |
| 4 | Hence c ≤ f(r) fails for every f at r_× = 1 for **tuned** literal chains (codimension ~(m² − 1)² + m² − 1, matched by the free parameters) | [heuristic, tuned]; audit sweep 10: the count omits the translation-invariant dimension-1 operators J_L^a − J_R^a (uniform field, DM/spin-current terms) generated at O(λ²), so it may be short by m² − 1 | §3.2 |
| 4′ | An r_× = 1 bond has no global symmetry beyond local ones and one Z₂ (adversary CB3) | [proved] | §3.2 |
| 5 | Literal ring ED of the m = 2 rank-one chain reproduces λ² × Heisenberg, deviations ∝ ε² (L = 5, 6); the untuned chain is XYZ + DM + chirality at O(ε²) | [numerical] | §3.3, `ed_rank1.py`, `tune_rank1.py` |
| 6 | Any f with c ≤ f(r) for all chains would bound c at every fixed d (r_× ≤ d² − 1) | [proved, trivial] | §3.4 (= adversary PC1) |
| 7 | Window lemma + item 2 ⇒ bounded c at fixed order for quadratic label chains only; in general no bound | [proved] / [heuristic] | §4 |

## 1. Definitions and calibration table

For a bond h on C^d⊗C^d (index d·a + b) let R(h) be its realignment. r_full = rank R(h); r_× (connected OSR) = rank of
R(h) with vec(1) projected out on both sides, as in signs_r4/antisym lemma A2. This removes constants and all one-site
parts; it is the rank the window lemma bounds. r_min = minimal OSR over h → h + a⊗1 − 1⊗a + const, which leaves
Σ_j h_{j,j+1} unchanged; r_min = r_× + [the total on-site term is not ∝ 1]. Note r_× ≤ d² − 1, not (d² − 1)² as written
in ATTACK.md PC1 (R(h) is d² × d²).

`python osr.py` [numerical for the ranks; c values recalled or from the cited files]:

| bond | d | r_full | r_× | r_min | c |
|---|---|---|---|---|---|
| XX | 2 | 2 | 2 | 2 | 1 |
| Heisenberg S = ½ | 2 | 3 | 3 | 3 | 1 |
| critical TFIM (XX + Z⊗1) | 2 | 2 | 1 | 2 | ½ |
| Σ X_j Z_{j+1} (Majorana chain with one bond per site) | 2 | 1 | 1 | 1 | ½ — **corrected (adversary CB5, audit item 77): a degenerate point, not a CFT (2^{L/2}-fold degenerate open ground state); the transverse-field Ising chain already gives r_× = 1, c = ½** |
| m decoupled XX, m = 2, 3 | 2^m | 2m | 2m | 2m | m |
| SU(n) swap, n = 3, 4, 5 | n | n² | n² − 1 | n² − 1 | n − 1 |
| Z₆ clock, (S⊗S† + h.c.) + g(Z + Z†) | 6 | 3 | 2 | 3 | 1 (BKT phase) |
| Takhtajan–Babujian S = 1 | 3 | 9 | 8 | 8 | 3/2 |
| SU(2) Hubbard (JW, U = 4) | 4 | 5 | 4 | 5 | 2 (metal) |
| SU(3) Hubbard (JW, U = 4) | 8 | 7 | 6 | 7 | 3 (metal, generic filling) |
| d = 4 SU(3) t-J (`candidates/r4_hier_tJ.py`) | 4 | 15 | 15 | 16 | 3 |
| adversary: Blume–Capel tricritical (ATTACK.md PC2) | 3 | | 1 | | 7/10 |
| §3 rank-one chain, m = 2 / 3 / 4 | 8 / 35 / 94 | 2 | 1 | 2 | 1 / 2 / 3 at second order |

The brief's "decoupled XX: r = 2m + 1" counts the identity as well; the connected rank is 2m. All textbook chains satisfy
c ≤ r_×/2. Free fermions and Hubbard metals saturate it: each complex hopping channel carries two rank units and
c = 1. Interacting chains with large symmetry are far below it, for example SU(n) with c = n − 1 at r_× = n² − 1. The
natural conjecture "c ≤ r_×/2" is broken at r_× = 1 by the Blume–Capel tricritical point (c = 7/10) and by the
Landau–Ginzburg multicritical points (c → 1) [read, PC2]. §3 breaks every f.

## 2. Quadratic fermions: c ≤ r_×/2 [proved]

Chain with 2N Majoranas per site, H = (i/4) Σ_j [γ_jᵀ A γ_j + 2 γ_jᵀ M γ_{j+1}], A real antisymmetric, M real.

*OSR.* In Jordan–Wigner form γ_a(j) = S_{<j} γ̃_a with S_{<j} the parity string, so
γ_a(j) γ_b(j+1) = (γ̃_a P_j) ⊗ γ̃_b with P_j the site parity. The 2N operators γ̃_a P are distinct Pauli strings,
as are the γ̃_b, and all are traceless. Hence the connected realignment is Σ_ab M_ab vec(γ̃_aP) vec(γ̃_b)ᵀ and
r_× = rank M. On-site terms do not change it, and neither does conjugation by u⊗u.

*c.* The Bloch matrix is h(k) = i(A + Mz − Mᵀ/z), z = e^{ik}. p(z) = det(Mz² + Az − Mᵀ) has degree ≤ 2N + ρ, with
ρ = rank M, since at most ρ rows can contribute z². It vanishes at z = 0 to order ≥ 2N − ρ, since −Mᵀ has rank ρ.
So it has ≤ 2ρ nonzero roots, and in particular ≤ 2ρ zeros on |z| = 1 counted with multiplicity. With the nogo
normalisation c = N_cross/4 (nogo B, [read]), this gives **c ≤ ρ/2 = r_×/2**. Number-conserving hopping of complex
rank ρ_c has ρ = 2ρ_c and c ≤ ρ_c. Sharp: (r − N)₊ XX channels plus the remaining critical Ising channels give
c = r/2 for every r ≤ 2N.

`python ff_osr.py` [numerical]: r_× = rank M for N = 1, 2, 3 and all ranks. Of 400 random chains per (N, rank),
N ≤ 4, none exceeds rank/2, and the structured examples hit rank/2 exactly.

The argument is the band zero count of nogo B with the rank made explicit as OSR. It uses quadraticity essentially:
interacting bonds have no Bloch determinant, and §3 shows that nothing like it survives.

## 3. No bound in terms of OSR

### 3.1 Rank-one second-order universality [proved]

*Construction.* Site space C^n = L ⊕ E_A ⊕ E_B with L = C^m the low space (energy 0), E_A = ⊕_s E_A^s with shell
energies D_s and E_B = ⊕_t E_B^t with shell energies D′_t (s, t = 1 … S, S = m² − 1, all D_s + D′_t > 0).
A and B are Hermitian. A connects only L ↔ E_A and B connects only L ↔ E_B. The bond is

  h = λ A⊗B + H₀⊗1,   H₀ = diag(0_L + λ²·c_L, D_s on E_A^s, D′_t on E_B^t),

with c_L an on-site counterterm in the low block. So r_× = 1 and r_full = r_min = 2.

*Second order.* V_{j,j+1} = λ A_j B_{j+1} takes L⊗L to E_A^s ⊗ E_B^t. The only way back to L⊗L is V_{j,j+1}
itself: V_{j−1,j} would act with B on site j, which is in E_A, and B annihilates E_A, and similarly on the other
side. Hence

  H_eff⁽²⁾ = −λ² Σ_{j} Σ_{s,t} C_st X_s(j) ⊗ Y_t(j+1),   C_st = 1/(D_s + D′_t),
  X_s = P_L A Π_{E_A^s} A P_L ⪰ 0,   Y_t = P_L B Π_{E_B^t} B P_L ⪰ 0.

This is exactly nearest-neighbour, with no three-site terms. Third order vanishes: the middle V would have to take
(E_A, E_B) on (j, j+1) back to an excited state, but A and B only connect L with E. Conversely, any PSD X_s, Y_t can be
realised: factor X_s = Σ_k |v_k⟩⟨v_k| and put A = Σ_k (|e_{s,k}⟩⟨v_k| + h.c.), so dim E_A^s = rank X_s.

*Hitting a target.* Write the traceless parts X_s = Σ_μ X̂_{sμ} T_μ + (tr)·1, and similarly for Y, in an
orthonormal traceless Hermitian basis T_μ. The connected part of H_eff⁽²⁾ is −λ² Σ_{μν} (X̂ᵀ C Ŷ)_{μν} T_μ⊗T_ν. A
Cauchy matrix with distinct D_s and distinct D′_t is invertible. Given any real target K (the connected part of h_t;
K = 1 is the swap), take X̂ = U s^{−1/2} Q and Ŷ = −Vᵀ s^{−1/2} Q K, where C = U s Vᵀ is the SVD and Q is orthogonal.
Then X̂ᵀ C Ŷ = −K. Making X_s, Y_t PSD only needs a shift by −λ_min·1, which changes one-site terms and constants. The
one-site terms are cancelled by c_L. Each X_s and Y_t then has rank ≤ m − 1, so n ≤ m + 2(m − 1)(m² − 1). ∎

*Why A ≠ B.* With a single operator (h = λ A⊗A) the connected coupling is −X̂ᵀ C X̂ ⪯ 0 (C is PSD for D = D′). That is
always "ferromagnetic", e.g. −(XX + YY) at m = 2 but never the antiferromagnetic swap. With A ≠ B the sign is free.

*Check* (`python rank1_universal.py 2 3`) [numerical]: the predicted connected part equals the swap to 10⁻¹¹. The
exact des Cloizeaux effective Hamiltonian from full diagonalisation of 2 sites (n² = 64 and 1225) deviates from
λ²·swap (connected part) by 6.8·10⁻³, 1.7·10⁻³, 4.3·10⁻⁴ at m = 2 and 5.1·10⁻⁴, 1.3·10⁻⁴, 2.9·10⁻⁵ at m = 3,
for ε = λ‖A‖‖B‖ = 0.2, 0.1, 0.05: the error is ∝ λ², i.e. of relative order λ². The 3-site (m = 2) H_eff equals
h₁₂ + h₂₃ up to the same O(λ²) relative error.

*Cost.* The construction carries a coefficient hierarchy: shells D ∈ [1, 2^{m²−2}] (geometric, ratio 2),
‖A‖ = ‖B‖ = 5.9, 34, 135 at m = 2, 3, 4, and effective J = λ² ≲ (‖A‖‖B‖)^{−2}. It is an existence argument about OSR,
not a simple Hamiltonian.

### 3.2 Infrared transfer [heuristic, tuned]

H_full = λ²[Σ h_t + λ² W + …] on the low space, where W has terms of range ≤ 4. For h_t = SU(m) swap the IR is
SU(m)₁ with c = m − 1 [recalled]. Every SU(m)₁ primary carries momentum 2πk/m, so lattice translation alone forbids
them, whether or not SU(m) is present. Translation-invariant perturbations that do matter are:
(i) the marginal current–current couplings J_L^a J_R^b M_ab, (m² − 1)² of them, including anisotropy and DM-type
antisymmetric parts;
(ii) the uniform fields Σ_j T^a_j → J_L^a + J_R^a, m² − 1 of them, dimension 1 (missed in my draft; adversary CB2).
The chirality-type three-site terms change only the chiral velocities.

The isotropic point lies on a separatrix: at m = 2, XYZ anisotropy gaps, while easy-plane XXZ keeps c = 1. The
adversary's independent rebuild finds the untuned chain fully anisotropic (XYZ + DM) at O(ε²) [read, CB2]. My L = 6
ring (§3.3) agrees: the triplet splits by 0.18 at ε = 0.3 and by 0.048 at ε = 0.15. Untuned, the literal chain is
therefore expected to be gapped in the deep IR, with a gap ~exp(−const/ε²) that no finite numerics resolves.

*Tuning count.* The second-order map K ↦ (connected NN coupling) is the identity (§3.1), and the NN deviation δK
maps one-to-one onto M at leading order. The on-site counterterm c_L controls the fields. The free parameters
((m² − 1)² + (m² − 1)) therefore match the codimension, with an invertible linear map, and an implicit-function
argument puts a tuned point within O(λ²) of the untuned one [heuristic: assumes a smooth lattice-to-continuum map
of the marginal couplings]. `tune_rank1.py` carries out the first step at m = 2, ε = 0.3: a fixed-point iteration on K
makes the **exact all-order two-site** exchange tensor isotropic to 2·10⁻¹⁰ in six steps. The L = 5 ring splittings
barely move (0.0025, 0.078 → 0.0017, 0.080). So the remaining anisotropy, and a larger P/T-odd splitting of the two
momentum doublets (scalar-chirality type, allowed because A ≠ B breaks reflection), sit in the ≥ 3-site O(λ⁴)
terms, which a full tuning must also absorb. I did not do that.

*No symmetry help (adversary lemma CB3) [proved; re-derived].* If (u⊗u)h(u⊗u)† = h with h = A⊗B + one-site
terms, then uAu† = αA and uBu† = B/α with α = ±1, because conjugation preserves the real spectrum of A. Elements with
α = 1, which include the whole identity component, then commute with H site by site: they are local, not global,
symmetries. For the swap target they must act as scalars on L. So an r_× = 1 chain can protect nothing beyond a Z₂,
which is consistent with the r_× = 1 examples TFIM (c = ½) and Blume–Capel tricritical (c = 7/10) being Z₂-protected
or tuned points.

Statement: **[proved] for the second-order effective model, any c at r_× = 1; [heuristic, tuned] for literal chains,
at codimension ~m⁴.** Whether c ≤ f(r_×) holds for symmetry-protected or generic (untuned) critical chains is not
settled here. CB3 shows it is not empty: protecting a large label sector needs a large symmetry, and a symmetry G
acting irreducibly on the site and coupled through its adjoint channel forces r_× ≥ dim 𝔤. If the IR is then a G_k
WZW model, c = k dim 𝔤/(k + h^∨) < dim 𝔤 ≤ r_× [proved modulo the IR identification]. This suggests
"symmetry-protected ⇒ c < r_×" as a conjecture, but I have not tested it beyond WZW cases.

At the level of effective models, the bond OSR carries no information about c: up to O(λ²) relative corrections, an
r_× = 1 chain can be any chain.

### 3.3 Literal ED of the m = 2 rank-one chain [numerical]

`ed_rank1.py`: ring of L sites of C^8 with bond λA⊗B + H₀⊗1, spectrum (E − E₀)/λ² against the Heisenberg (swap)
ring.

| L | Heisenberg (E − E₀) | rank-one, ε = 0.3 | rank-one, ε = 0.15 |
|---|---|---|---|
| 5 | 0 (×4), 2.236 (×2), 2.618 (×2) | 0, 0.003, 0.078, 0.080, 2.171, 2.248, 2.434, 2.436 | 0, 0.0006, 0.020, 0.021, 2.219, 2.239, 2.570, 2.571 |
| 6 | 0, 1.3695 (×3), 2.606, 3.044 (×3) | 0, 1.231, 1.335, 1.416, 2.534, 2.876, 2.879, 2.954 | 0, 1.334, 1.361, 1.381, 2.587, 3.001, 3.002, 3.021 |

All splittings and shifts shrink by ≈ 4 when ε halves (∝ ε²). So the literal r_× = 1 chain on C^8 is λ² × the
Heisenberg chain plus an O(ε²) perturbation that breaks SU(2) and P/T, as §3.2 expects. Logs: `log_ed_L5.txt`,
`log_ed_L6.txt`, `log_tune_eps0.3.txt`, `log_rank1_universal.txt`.

### 3.4 Two remarks

* (= PC1) r_× ≤ d² − 1 for every bond on C^d, so "c ≤ f(r_×) for all chains" would give c ≤ f(d² − 1) at every fixed d.
  That is stronger than the c–d boundedness question, and it contradicts the project's d₀ = 4464 family (c = n + 1
  for all n, conditional on the Wilsonian input of STATUS.md item 3) [read]. §3.1 gives the contradiction without that
  input, up to §3.2's caveat.
* The second-order mechanism is the "Cauchy amplification" in PC1: the rank of the effective bond is the rank of the
  resolvent kernel 1/(D_s + D′_t), up to the number of distinct intermediate levels. §3.1 shows that this
  amplification is not just generic but complete: every connected coupling matrix is reached.

## 4. Consequences for d = 4 label mechanisms

Setting: objects x, y with label spaces C^n on a literal d = 4 chain; the order-k effective label Hamiltonian
H_eff⁽ᵏ⁾ (around a classical face, windows R ≤ 3k + 1). Window lemma A2 [read]: connected OSR of the effective label
bond ≤ r(R) := (R − 1)·16^{R/2}.

**Proposition 4.1 [proved, for the fixed-order effective model].** If H_eff⁽ᵏ⁾ restricted to the label sector is, up to
on-site unitaries, a quadratic fermion chain in label modes (nearest-neighbour between objects), then its central
charge is ≤ r(R)/2 ≤ (3k)·16^{(3k+1)/2}/2, independent of n. Proof: §2 applied to the label chain, with r_× ≤ r(R).

**Proposition 4.2 [proved].** No statement "c(H_eff⁽ᵏ⁾) ≤ F(k)" follows from the window lemma alone. By §3.1, a label
chain whose bond has r_× = 1 has, one order later, an arbitrary bond on its low label space. In the label setting this
means a rank-one object contact with label-resolved virtual excitations of the objects, and it is consistent with
lemma A because the next-order window covers both objects. So bounded OSR at order k does not bound c at order k + 1
or in the IR of the order-k model. In a literal chain, turning this into large c costs the tuning of §3.2.

Caveats (both directions): (i) c of the fixed-order effective model and c of the literal chain can differ. Higher orders
are perturbations of relative size ε^{Δk} and can be marginal or relevant (§3.2; hierarchy README §1 for the t-J case).
(ii) An effective label chain that is gapless at fixed order may be degenerate rather than critical (PC3). (iii) A
fixed-order bound like 4.1 holds only while the effective model is controlled, i.e. for L below the scale where the
order-(k + 1) terms matter.

What this does to open item 2 ("no bound on c for label chains that are not SU(n) and have small operator rank"):
**the bound does not exist in that generality** (exactly for effective models, up to tuning for literal chains). A non-SU(n) label chain with small rank is not obstructed by rank. It
needs a symmetry/stability argument like any other chain. For the d = 4 programme this is good news and bad news. The
window lemma does not forbid growing c through label chains with low-rank contacts. But it also certifies nothing: the
c of such a label chain must be established directly, with entanglement estimators, as for any candidate.

A d = 4 realisation of §3.1 at the object level would need a rank-one contact A⊗B between neighbouring objects,
≈ 2(m − 1)(m² − 1) internal excitations per object with label-resolved matrix elements, and a geometric ladder of
excitation energies. An object of s sites has 4^s states, so the count needs s ≳ (3/2) log₂ m. Lemma A4 (lower-order
partial windows) and the coefficient hierarchy make this unattractive [heuristic, not pursued].

## 5. Numerics not done / aborted

* iDMRG of the m = 2 rank-one chain (`dmrg_rank1.py`) was aborted. With the coefficient hierarchy (spectral range
  ≈ 5·10³/ε² in units of J), TenPy's iDMRG had not finished the product-state starts after 15 min
  (`log_dmrg_m2_eps0.3_aborted.txt`). It would not settle the question anyway: the untuned chain should read c ≈ 1
  up to ξ ~ exp(const/ε²) (adversary CB2(a)). The ring spectra of §3.3 are the literal-chain check.
* m = 3 (n = 35) literal chain: only the exact two-site H_eff (§3.1); a ring is out of reach (35⁵ ≈ 5·10⁷).

## 6. Response to the adversary ([../adversary/ATTACK.md](../adversary/ATTACK.md))

* **PC1 / CB0** (a general OSR bound would bound every fixed-d chain; rank is not RG-invariant): agreed and used
  (§3.4). §3.1 turns the "Cauchy amplification" remark into an exact universality statement. The adversary accepts
  the correction r_× ≤ d² − 1.
* **PC2** (calibration; c ≤ r/2 false at r = 1 via Blume–Capel tricritical c = 7/10): accepted, §1. §3.1 extends it
  from c = 7/10 to any c at r_× = 1, at second order, tuned for literal chains.
* **PC3** (degenerate points): §3's target is the non-degenerate Heisenberg/SU(m) chain. The literal spectra (§3.3)
  show the Heisenberg multiplets split only at O(ε²).
* **CB1**: stands, nothing to change.
* **CB2 / top item 1** (the headline holds only for the second-order model; the literal chain needs codimension
  ~m⁴ tuning; uniform fields were missing): **accepted.** The headline, item 4 of the table and §3.2 now say
  "[heuristic, tuned]". The fields are added, together with the counting argument that the free parameters match the
  codimension. My own L = 6 data and the two-site tuning run confirm the untuned XYZ-type anisotropy.
* **CB3** (r_× = 1 ⇒ at most Z₂ beyond local symmetries): re-derived and adopted in §3.2. I add "c ≤ f(r_×) for
  symmetry-protected or generic critical chains" as the open question, with the WZW observation c < dim 𝔤 ≤ r_×.

## Files

* `osr.py`: OSR utilities and the §1 table (< 5 s).
* `ff_osr.py`: §2 checks (~2 s).
* `rank1_universal.py [m …]`: §3.1 construction and exact effective-Hamiltonian checks (m = 2, 3: ~5 s).
* `ed_rank1.py L eps…`: §3.3 literal ring ED (L = 5: ~70 s per ε). Logs `log_ed_L5.txt`, `log_ed_L6.txt`.
* `tune_rank1.py eps`: §3.2 two-site all-order tuning of K at m = 2 and the L = 5 rings before/after (~1 min).
* `dmrg_rank1.py m eps chis…`: §5 iDMRG (aborted). Log `log_dmrg_m2_eps0.3_aborted.txt`.
* Logs: `log_rank1_universal.txt`, `log_ed_L5.txt`, `log_ed_L6.txt`, `log_tune_eps0.3.txt`.
