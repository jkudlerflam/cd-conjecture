# Which constructive-RG theorems could close the d = 8 infrared step

**Status: WIP (December 11, 2026).** A literature map with a hypothesis-by-hypothesis check.
Nothing here proves a new theorem. The conditional theorem in Section 5 is a *candidate statement*. Its RG half is an extension of published theorems that has not been carried out.

## Claim (short form)

1. The closest published theorems are Porta–Scola–Singh 2025, Theorem 2.6 (1D lattice, N_f Fermi points) and Mastropietro–Porta 2022, Theorem 4.1 (multichannel edges). Their band hypotheses are *exactly* the ones the d = 8 leading band satisfies: simple Fermi points, nonzero velocities, arbitrary signs and magnitudes, and the pair-difference non-resonance. Pair-difference non-resonance is equivalent to the repo's distinct-pair-sum condition. [read; equivalence checked below]
2. Fermi-point renormalisation for many Fermi points is handled in both papers without external fields. The physical μ stays fixed, one counterterm ν_ω is introduced per Fermi point, and the interacting Fermi momenta k_F^ω(λ) = k_F^ω + O(λ) are *outputs*. This settles the INFRARED.md worry about pinning individual Fermi points at the level of method. [read]
3. Smallness that depends on n is harmless. For each n a separate Hamiltonian with t = t(n) < t_0(n) is allowed, and d = 8 stays fixed. [assessment]
4. Six-fermion and longer resonant monomials are irrelevant by power counting (scaling degree 2 − m/2 < 0 for m ≥ 6 fields) and are absorbed by the generic tree bounds. The stated theorems, however, assume a **two-body density–density** lattice interaction. The d = 8 logical interaction is a general even, U(1)-invariant, many-body, two-cell interaction, so a method-level extension is needed. [read for the hypothesis; recalled/assessment for the extension]
5. No theorem in this class gives a central charge for a c = 1 or multichannel Luttinger liquid. The only rigorous non-integrable central-charge result found is Giuliani–Mastropietro 2013 (c = 1/2 for perturbed 2D Ising, via finite-size free energy). The theorems give exponents, Ward identities, conductance and response functions. [read / searched]
6. **The genuine obstruction is upstream of the RG.** No theorem represents the d = 8 spin model as a lattice-fermion model of class Y with a controlled remainder, uniformly in volume and imaginary time. The d = 8 model has a degenerate, non-quadratic on-site gapped manifold, hard walls (U = t^−30), and an O(t^15) defect-mixing remainder. Every block-diagonalisation, quasi-adiabatic or quantum Pirogov–Sinai theorem located needs a *gapped* effective sector or gives only finite-order or prethermal control. [read/abstract/recalled as tagged]

A second, conceptual gap concerns the conclusion: unequal dressed velocities give a multi-velocity Gaussian current theory, not a single-velocity Virasoro CFT (INFRARED.md, last paragraph).

## Tags used here

[read] means the statement was taken from the paper's full text, fetched online. The text was read through an extraction tool, so verbatim quotes are short. [abstract] means only the abstract was read. [recalled] means from memory and not reopened. [checked] means re-derived here. [assessment] marks my judgment. arxiv.org and export.arxiv.org are blocked by the session proxy for shell tools. The texts came through the WebFetch tool, institutional mirrors (air.unimi.it) and ar5iv.

## 1. The target: the d = 8 logical model "Y_8"

From [NORMAL_FORM.md](../../d8_microscopic_matching_20261207/NORMAL_FORM.md), [LOW_ENERGY.md](../../d8_microscopic_matching_20261207/LOW_ENERGY.md) and [analytic.md](../../d8_arbitrary_chirality_20261207/analytic.md), at fixed n with t < t_0(n), in the selected wall sector:

- **Code:** n logical spinless fermions per cell (JW of the pinned payload), with exact U(1) charge Q = 2N on the code. Translation is by one cell.
- **Quadratic part:** t^12 · h(k), with h(k) = e^{ik}T + e^{−ik}T^T + uI + iχJ (an n×n symbol, trigonometric polynomial of degree 1). It has 2F_n simple Fermi points, F_n of each chirality, and all unordered pair sums are distinct mod 2π. TR is broken (iχJ), so the velocities are unequal and |v_R| ≠ |v_L| in general.
- **Interaction:** Σ_X E_X with ‖E‖_κ ≤ C_n t^14, supported on two adjacent cells, inside the pinned block. It is even, U(1)-invariant and translation invariant, and it is a general number-conserving operator on 2n orbitals: quadratic corrections, quartic and higher up to 4n-body. Its connected density part is nonzero at n = 2 ([COEFFICIENT.md](../../d8_microscopic_matching_20261207/COEFFICIENT.md)). In band units the relative size is ε := t^2.
- **Remainder:** R with ‖R‖_κ ≤ C(t^15) mixes the code with gapped defects. The defect sector has gaps ≥ 1/2 (carriers, Q walls at U = t^−30) and ≥ λ = t^5 (occupied endpoints). These act inside the full rotated operator together with λA and λ²B, which annihilate the code.
- **Boundary:** the JW closing bond carries a parity-dependent twist.

Y_8 means the first three items, without R, as a lattice fermion model.

## 2. Theorems located

### T1. Porta, Scola, Singh, "Large scale dynamical response of interacting 1d Fermi systems", arXiv:2509.08665 (2025) [read]

- **Model:** spinless or M-component fermions on a periodic 1D lattice. Single-particle H is finite range and translation invariant. Eq. (2.18) gives the interaction λ Σ (n_x − ½) w(x−y) (n_y − ½), two-body density–density, with w finite range and ŵ real analytic.
- **Assumption 2.1:**
  - (i) Near μ, in a window Δ, the spectrum is a union of strictly monotone smooth branches e_ω, ω = 1…N_f.
  - (ii) e_ω(k_F^ω) = μ and v_ω ≠ 0.
  - (iii) The branches are non-degenerate and the Fermi points distinct.
  - (iv) k_F^{ω1} − k_F^{ω2} = k_F^{ω3} − k_F^{ω4} mod 2π only if ω1 = ω2 and ω3 = ω4, or ω1 = ω3 and ω2 = ω4.
  - Remark 2.2: N_f is even and the net chirality is zero.
- **Theorem 2.6:** for |λ| < λ̄ and adiabatic parameter η < η_0, with β, L large, the dynamical density and current response has the multichannel Luttinger form. It has renormalised velocities v_ω(λ) = v_ω + O(λ) and a symmetric forward matrix Λ = λ + O(λ²) with zero diagonal. Remark 2.8 gives the explicit N_f = 2 formula with the factor (4πv − λ)/(4πv + λ).
- **Fermi points:** Eqs. (4.48)–(4.53) add and subtract Σ_ω ν_ω ψ⁺ψ⁻ with |ν_ω| ≤ C|λ|. The renormalised Fermi points satisfy e_ω(k_F^ω(λ)) − μ + ν_ω = 0 as β, L → ∞, with |k_F^ω(λ) − k_F^ω| ≤ C|λ|. μ is a fixed parameter. No external field is added; ν_ω is fixed inside the multiscale recursion.
- **Localisation (Def. 4.2):** keeps the (2,0,0), (4,0,0), (2,0,1) and (1,1,0) kernels. The quartic is reduced to n̂n̂ form by Eqs. (4.68)–(4.69). Eq. (4.62) is a general power-counting bound on any monomial.
- **Output:** response functions only. There is no free energy, entanglement or c, and λ̄ is not made explicit in N_f, v_min or the non-resonance gap.

### T2. Mastropietro, Porta, "Multi-channel Luttinger liquids at the edge of quantum Hall systems", Comm. Math. Phys. (2022), arXiv:2108.13708 [read: Sections 2, 4, 6, 8; Section 9 not reached]

- **Model:** lattice fermions on a cylinder (periodic x_1, Dirichlet x_2) with M internal states. Hopping is finite range, nearest and next-nearest without loss of generality. The interaction is a two-body density–density λV with finite-range w.
- **Assumption 2.1:**
  - (a)–(c) Only edge branches lie in a window around μ. They have bounded derivatives and v_ω ≠ 0. Velocities need not be distinct, and counter-propagating modes are allowed (only sgn v_ω enters).
  - (d) Eqs. (2.24)–(2.25) require a gap γ > 0 with |k^{ω1} − k^{ω2}| ≥ γ and |(k^{ω1} − k^{ω2}) − (k^{ω3} − k^{ω4})| ≥ γ except in the trivial pairings. This is the same non-resonance as T1, made quantitative.
  - Spin-degenerate edges are excluded (Remark 2.2c).
- **Theorem 4.1:** for |λ| < λ_0 the edge conductance is G = Σ_ω sgn(v_ω)/2π, which is universal. Large-scale edge correlations are those of a multichannel Luttinger model, with anomalous Ward identities (4.5)–(4.8). The Drude weight and susceptibility are not universal.
- **RG input:** one counterterm μ_ω = μ + O(λ) per edge mode (Eqs. 6.18–6.19, Prop. 6.2, Remark 6.3, citing Prop. 9.4 of AMP). Shifted Fermi momenta are k_F^ω(λ) = k_F^ω + O(λ) (Eq. 6.33). Velocity flow obeys |v_{h,ω} − v_ω| ≤ C|λ|. Theorem 8.5 gives vanishing of the beta function for the n_e-channel reference model "for arbitrarily many chiralities", with |β^v| ≤ C s² 2^{θj} and |β^λ| ≤ C s² 2^{2θj}.
- **Limits:** L → ∞ first, then β → ∞.

### T3. Antinucci, Mastropietro, Porta, "Universal edge transport in interacting Hall systems", CMP 2018, arXiv:1708.08517 [abstract]

Covers a single chiral edge mode (for example the interacting Haldane model), with quantised edge conductance and Drude weight/susceptibility relations. It is superseded for our purposes by T2, which cites its Prop. 9.4 for the counterterm fixing. With one chiral mode it does not apply to Y_8.

### T4. Benfatto–Falco–Mastropietro, "Universality of one-dimensional Fermi systems I, II", CMP 330 (2014), arXiv:1303.3681, 1303.3684 [read: I, Thm 1.1; II: abstract only]. Benfatto–Mastropietro, arXiv:0907.2837 and 0909.2707 [abstract]

- **BFM I:** the extended Hubbard model (spin ½, nearest-neighbour hopping, density–density v with exponential decay) with two Fermi points ±p_F. p_F is fixed by inverting μ̄ = μ + ν(λ, p_F) (§2.9). It needs p_F ≠ 0, π/2, π and λ v̂(2p_F) ≥ 0. It gives anomalous exponents, power-law decay with log corrections, and Borel summability.
- **BFM II** and **BM 2010:** Haldane/Kadanoff relations (K from the susceptibility and Drude weight) for "a generic lattice fermionic model or a quantum spin chain with short range weak interaction". These relations use the emergent Ward identities and vanishing of the beta function of the reference Luttinger model (Benfatto–Mastropietro 2004–05) [recalled].
- **Scope:** only two Fermi points or one spin-degenerate pair. They show the general-interaction lattice case is routine for N_f = 2. [abstract, recalled]

### T5. Giuliani, Mastropietro, "Universal finite size corrections and the central charge in non-solvable Ising models", CMP 2013, arXiv:1211.3030 [read: Thm 1.1 and discussion]

- **Model:** 2D Ising with nearest-neighbour coupling plus a small ferromagnetic finite-range λ.
- **Result:** at β_c(λ), f_ℓ = f_∞ + (cπ/6)/ℓ² + o(ℓ^−2) with c = 1/2. It uses RG and a correlation inequality valid only for λ ≥ 0.
- **Scope:** the authors state that the analogous c = 1 statement (8-vertex, Ashkin–Teller, i.e. Luttinger class) is expected but unproved. This is the only rigorous non-integrable central-charge theorem found. A literature search for a rigorous T² free-energy coefficient for interacting 1D lattice fermions found only physics papers (for example arXiv:0707.4422). [searched]

### T6. Gapped block-diagonalisation and effective Hamiltonians

- **Fröhlich–Pizzo, arXiv:1812.02457** [abstract, via lit_ir_step]; **Del Vecchio–Fröhlich–Pizzo–Rossi, arXiv:2007.07667 and 2108.13907** [abstract]. Local Lie–Schwinger conjugations give gap persistence uniformly in length for on-site gapped H_0 plus t·(short-range). The non-degenerate on-site ground state is [recalled]. The conclusion needs the perturbed ground state to remain gapped, so it fails for a gapless logical sector.
- **Datta–Fernández–Fröhlich** (JSP 84, 1996; math-ph/9809007) and **Borgs–Kotecký–Ueltschi** (CMP 181, 1996) [abstract, via TOOLBOX.md]. These are quantum Pirogov–Sinai methods: effective Hamiltonians to finite order around degenerate classical ground states. They need a Peierls condition (finitely many gapped ground states), so the gapless target is excluded.
- **Bravyi–Hastings–Michalakis, arXiv:1001.0344** [recalled]: stability of the gap for frustration-free commuting-projector Hamiltonians with local topological order. Gapped only.
- **Hastings, "The stability of free Fermi Hamiltonians", arXiv:1706.02270** [read: Thm 1]: gap stability for *gapped* quadratic fermions under weak local interactions. Gapless Fermi points are not covered.
- **De Roeck–Salmhofer, CMP 2019** [recalled]: persistence of exponential decay and gaps for weakly interacting gapped lattice fermions via Euclidean cluster expansion. Gapped only, but its Euclidean technology is the natural tool for integrating out the defect sector (Section 5, step X).
- **Yin–Lucas, arXiv:2209.11242; Chen–Lucas–Yin review, arXiv:2303.07386 §7** [abstract / read in lit_ir_step]. Quasi-local Schrieffer–Wolff can only be iterated to k* ~ (Δ/ε)^a, leaving an exp(−(Δ/ε)^a) remainder. A complete quasi-local block diagonalisation is impossible (orthogonality catastrophe). This yields prethermal or long-time statements, not ground-state infrared statements.

## 3. Hypothesis table: T1 (and T2 where different) against Y_8 and the microscopic model

| # | Hypothesis | Y_8 (logical model) | Microscopic d = 8 model | Notes and tags |
|---|---|---|---|---|
| H1 | 1D lattice fermions, finite-range translation-invariant hopping | **satisfied**: cell lattice, n orbitals, degree-1 symbol | **fails**: an 8-state spin chain with a non-quadratic degenerate on-site manifold | see the obstruction in §6 [assessment] |
| H2 | Spectrum near μ = union of monotone branches, v_ω ≠ 0 (T1 (i)–(ii); T2 (a)–(c)) | **satisfied** at fixed n: 2F_n simple transverse crossings | n/a | [proved in analytic.md]; minimum speed is n-dependent and small (bands.json) |
| H3 | Distinct Fermi points, non-degenerate branches | **satisfied** | n/a | "simple Fermi points" [proved] |
| H4 | Non-resonance k1 − k2 = k3 − k4 ⇒ trivial pairing; T2 adds a gap γ | **satisfied** | n/a | [checked] equivalent to distinct unordered pair sums including doubles: rewrite as k1 + k4 = k2 + k3 ⇒ {1,4} = {2,3}, i.e. (1=2, 4=3) or (1=3, 4=2). The quantitative γ(n) > 0 holds by compactness at fixed n. |
| H5 | Unequal velocities, counter-propagating modes, generic forward matrix | **satisfied/allowed** | n/a | T2: only sgn v_ω enters and velocities need not be distinct [read]. T1: v_ω arbitrary, Λ generic symmetric [read]. |
| H6 | Net chirality zero, N_f even | **satisfied** (F_n + F_n) | n/a | Remark 2.2 of T1 [read] |
| H7 | Interaction = two-body density–density λ Σ n_x w n_y | **fails as stated** | — | E_X is a general even U(1)-invariant 2-cell operator (pair hopping, correlated hopping, up to 4n-body). The RG localisation keeps only quadratic and quartic local parts. By H4 and exact U(1), the only marginal resonant quartics are ρ_aρ_b, as T1 already uses (4.68)–(4.69). Extension: [assessment, method-level, not in print for N_f > 2] |
| H8 | Six-fermion (and longer) resonant monomials | **harmless** | — | Scaling degree 2 − m/2 = −1 for m = 6. Covered by the general monomial bound (T1 Eq. 4.62) once the bare kernels have finite weighted norm. ‖E‖_κ with exponential support weight bounds the m-field kernels because m ≤ 2n·\|X\|. [assessment]; the bare-norm check has not been done |
| H9 | Interaction instantaneous (Hamiltonian) | satisfied for Y_8 | **fails** after integrating defects | Integrating defects gives retarded kernels with time decay at rate ≥ c·t^5 (physical), i.e. ≥ c t^−7 in logical units. RG handles such kernels by the same bounds [recalled: retarded kernels in Mastropietro's electron–phonon work]. Not stated in T1/T2. |
| H10 | Smallness \|λ\| < λ̄, uniform in β, L | **satisfied for t < t_1(n)**: relative coupling ε = t^2 | — | λ̄ depends on N_f, v_min, γ, Δ. All are fixed at fixed n, and t may depend on n in the conjecture. [assessment] |
| H11 | Fermi-point counterterms without external fields | **satisfied** | — | One ν_ω per Fermi point, μ fixed, k_F(λ) output [read T1, T2]. Shifts O(ε) ≪ γ(n)/4 keep H4 for the interacting points (INFRARED.md quarter-margin argument). Shifts of individual pockets are not constrained by canonical filling, so they are not needed. |
| H12 | Exact U(1), no anomalous terms | **satisfied** | satisfied (Q exact) | [proved, COEFFICIENT.md] |
| H13 | Real-analytic dispersion, real hopping or TR? | satisfied (trigonometric); TR broken by iχJ | — | T2 treats TR-broken Hall edges, so TR is not needed. For T1 [unclear, believed not needed] |
| H14 | Periodic boundary conditions in fermion variables | **subtle**: JW parity-dependent twist | — | Standard: split by fermion parity, each sector periodic or antiperiodic. Irrelevant as L → ∞ for local correlations. [assessment] |
| H15 | Grand-canonical Gibbs state, L → ∞ then β → ∞ | satisfied at the physical μ = 0 ray | **needs the sector-restricted state** | Wall positions are exactly conserved (d8_uniform_walls README). Competing sectors cost O(1), not extensive, energy. The unrestricted Gibbs state at L = ∞ and finite β contains a density e^{−βΔ_w} of wall defects. The theorem must use the selected-sector Gibbs state, or take β → ∞ with L. [assessment] |
| H16 | Conclusion includes c | **not provided** | — | T1: response; T2: conductance and Ward identities; T4: exponents. Only T5 gives c, for Ising. |

## 4. Answers to the five specific questions

- **(i) 2F Fermi points of one non-chiral band, unequal velocities, generic forward matrix.** Yes, for T1 (and T2 modulo its cylinder/edge packaging). Branches are local pieces of the spectrum, so several Fermi points of one band are just several ω. Arbitrary signs and magnitudes of v_ω are allowed, and Λ is whatever the model produces at O(λ). [read]
- **(ii) Six-fermion resonant monomials.** Not an obstruction. They are irrelevant (dimension ≥ 3) and controlled by generic tree/determinant bounds. The stated theorems never meet them because the bare interaction is two-body. Second-order generated six-point kernels are already present and handled in T1/T2. [assessment, consistent with T1 Eq. 4.62 read]
- **(iii) Smallness.** All margins (v_min, γ, window Δ, N_f) are n-dependent, so λ̄ = λ̄(n) and t_1(n) → 0 as n → ∞ (very fast here: |T_00| ~ 10^−115 at n = 11). This is no obstruction for the c–d conjecture. It asks for an unbounded sequence of Hamiltonians at fixed d, and each may have its own t(n). It does mean no uniform-in-n statement is available or needed. [assessment]
- **(iv) Central charge.** No theorem gives c for c = 1 or multichannel Luttinger liquids. The available routes are:
  - (a) Extend GM 2013 (T5) to the T² term of the free energy at β ~ L or L → ∞. For unequal velocities the coefficient is (π/12) Σ_a 1/|v_a*| (INFRARED.md), not c alone. Combined with T1's velocity poles it would count 2F_n level-one modes.
  - (b) Combine T1's current covariance with the repo's conditional Gaussian-current reconstruction ([MULTIVELOCITY_REVIEW.md](../../decisive_attack_20261028/exact/MULTIVELOCITY_REVIEW.md), Theorems 1–2 [proved there]). This gives 2F_n level-one chiral current algebras, but only under a full Wick/GNS hypothesis on the scaling limit that no RG theorem currently supplies for currents beyond two-point functions.
  - (c) Entanglement at fixed t: no rigorous interacting result found.
- **(v) The genuine obstruction.** H1, the reduction (Section 6). Secondary gaps: H7/H9 (an extension of T1 to general even, retarded interactions, believed routine), H16 (no c output), and the single-velocity issue for a *Virasoro* c.

## 5. Conditional theorem candidate

**Candidate Theorem (d = 8 multichannel Luttinger behaviour at fixed t).** Fix n, the carrier parameters and a point of the ray χ = βu where the leading symbol h(k) has 2F_n simple crossings and distinct pair sums (analytic.md). Fix t ∈ (0, t_0(n)) so that wall selection and the normal form hold. Work in the selected wall sector (an exactly conserved sector). Assume:

- **(X) Euclidean decoupling of the defect sector.** There are ε_* (with ε := t^2 < ε_*), C_n, κ > 0 and a time rate m ≥ c t^−7 (logical units) such that the following holds for all J ≥ 3 and β > 0. For every finite family of code-supported local observables, the sector-restricted Euclidean generating functional (rotated frame) equals Z_exc(J, β) times

  ∫ P_{h,β,J}(dψ) exp(−V(ψ) + (ψ, sources)),

  up to source-dependent terms that are analytic and decay exponentially in the source separations. Here P is the Grassmann Gaussian measure of t^12 h(k) on the n-orbital ring, with JW boundary condition by parity sector. V is even, U(1)-invariant and translation-invariant (space and imaginary time). Its 2m-field kernels W_{2m} obey the weighted bound

  ‖W_{2m}‖_{κ,m} ≤ C_n^m t^12 ε (in physical units, i.e. relative size ε to the band).

  This holds for m ≥ 1, with exponential decay in spatial diameter (rate κ) and in temporal diameter (rate m). The quadratic part may be absorbed into an analytic deformation h(k) → h(k) + O(ε).

- **(Y) Band class:** h(k) satisfies T1 Assumption 2.1 (i)–(iv) with margins (v_min, γ, Δ) depending only on n. This is [proved] by analytic.md and H2–H6 above.

- **(Z) RG theorem:** the extension of Porta–Scola–Singh Theorem 2.6 (equivalently Mastropietro–Porta Theorem 4.1 and Section 8 reduced to one dimension) to even U(1)-invariant interactions with summable many-body, retarded kernels in the class of (X). Its proof is expected to need only replacing the bare-kernel bounds; the localisation and the vanishing-beta-function input for the multichannel reference model are unchanged (T2 Thm 8.5, "arbitrarily many chiralities").

**Conclusion** (for ε < ε_0(n) ≤ ε_*):

1. Interacting Fermi points k_a* = k_a + O(ε) exist, one per bare point, with distinct pair sums. μ is fixed and no extra fields are added.
2. The code-projected density and current response, and the logical two-point function, have the multichannel Luttinger form with 2F_n dressed velocities v_a* = t^12 (n+3) ∂e_a(k_a)·(1 + O(ε)) (physical sites per unit time) and a symmetric forward matrix Λ = O(ε). Anomalous exponents are O(ε²). There are F_n positive and F_n negative velocity signs.
3. Physical correlations follow because the rotation is quasi-local with O_ℓ(√(λ/U) + λ) local errors and defect probabilities are O(t^15) per cell (LOW_ENERGY.md, refined bound). Physical local observables differ from code-projected ones by local, controlled corrections, so the physical ground state at fixed t has 2F_n gapless modes with these velocities.
4. **Not concluded:** a Virasoro c. This additionally needs either
   - (a) the T² free-energy theorem, which would give Σ_a 1/|v_a*| with level-one counting, or
   - (b) the Wick/GNS hypothesis of MULTIVELOCITY_REVIEW §4, giving 2F_n level-one chiral current algebras (Σ c_α ≥ 2F_n),

   together with a convention for c when the v_a* differ (INFRARED.md: a single physical conformal velocity is generically absent).

## 6. The genuine obstruction: hypothesis (X)

Every located theorem that removes a gapped sector does one of two things.

- **It needs the resulting effective model to be gapped** (T6: Fröhlich–Pizzo, DFPR, BHM, Hastings 2017, De Roeck–Salmhofer, DFF/BKU).
- **It stops at finite order or prethermal time** (Bravyi–DiVincenzo–Loss local SW; Yin–Lucas k* ~ (Δ/ε)^a with exp(−(Δ/ε)^a) remainder).

The repo's normal form is of the second type: a finite-order unitary with an O(t^15) defect-mixing R. Even an exponentially small remainder beats the 1/L level spacing only up to L ~ exp(c t^−a). That is the "prethermal Luttinger window", a weaker theorem that may be provable now.

The constructive-RG papers (T1, T2) integrate out gapped sectors only when those are **quadratic fermionic bands** (bulk bands in T2). The d = 8 defect sector is not quadratic. It consists of hard-core carriers, Q walls at U = t^−30 and occupied endpoints pinned at λ = t^5. On top of that, the code projector Z_X (which blocks logical hopping in the presence of a defect, k̂_X = Z_X k̂_X Z_X) couples the logical fermions to the defect occupation.

What (X) needs is a mixed expansion:

- a Dyson/Trotter **quantum-contour (polymer) expansion** in imaginary time for defect excursions, in the style of BKU/DFF;
- run on top of a **non-perturbative gapless Gaussian Grassmann reference** for the logical fermions;
- with polymer activities controlled uniformly in β despite the power-law logical propagator.

The time decay of polymers (rate t^5 ≫ bandwidth t^12) makes this plausible. lit_ir_step's "Theorem D" is the same statement for that repo's earlier model. I found no published example of this mixed expansion with a gapless reference. [assessment]

Because R is O(t^15) and the defect probability is O(t^15) per cell, the remainder is perturbatively tiny. The obstruction is **structural**: no available framework expresses a non-quadratic degenerate gapped manifold plus a gapless code as a Grassmann integral. It is not a smallness failure.

## 7. Suggested next steps

1. Prove (X) in a toy: one cell type with a single defect state of energy Δ coupled to a free 1D spinless band by Z-projected hopping. Show the polymer bounds uniform in β.
2. Write out (Z): check that the T1 bare-kernel bounds accept the weighted ‖·‖_κ class of the normal form (H8, H9).
3. A prethermal theorem: at fixed t, Luttinger asymptotics of code correlations on space-time scales up to exp(c t^−a), via Yin–Lucas-type iteration of the normal form. This is provable with current tools if (Z) is.
4. For c: the T²-coefficient extension of GM 2013 to multichannel Luttinger. This is the most direct "central-charge-like" observable and is velocity-weighted.

## How it was established

- Author: Claude Opus 5.5 subagent (literature workstream), December 11, 2026. Texts were fetched with WebFetch from air.unimi.it (MP 2022 accepted version), arxiv.org/html (PSS 2025), ar5iv (GM 2013, Hastings 2017) and arxiv.org/pdf (BFM I). Abstracts were read for AMP 2018, BM 2010 and DFPR 2020.
- Prior repo surveys reused, not re-read: [lit_ir_step](../../lit_ir_step/README.md), [rigorous_toolbox_map/TOOLBOX.md](../../rigorous_toolbox_map/TOOLBOX.md), [MULTIVELOCITY_REVIEW](../../decisive_attack_20261028/exact/MULTIVELOCITY_REVIEW.md).
- Checked by: nobody yet. The adversary workstream should attack H7, H8, H9 and H15, and the claim that n-dependent smallness is harmless.

## Sources

- [Mastropietro–Porta, arXiv:2108.13708](https://arxiv.org/abs/2108.13708), [accepted version (air.unimi.it)](https://air.unimi.it/retrieve/handle/2434/1020758/2334826/cmp44.pdf)
- [Porta–Scola–Singh, arXiv:2509.08665](https://arxiv.org/html/2509.08665v1)
- [Antinucci–Mastropietro–Porta, arXiv:1708.08517](https://arxiv.org/abs/1708.08517v3)
- [Benfatto–Falco–Mastropietro I, arXiv:1303.3681](https://arxiv.org/pdf/1303.3681); [II, arXiv:1303.3684](https://arxiv.org/pdf/1303.3684)
- [Benfatto–Mastropietro, arXiv:0907.2837](https://web3.arxiv.org/abs/0907.2837); [arXiv:0909.2707](https://arxiv.org/pdf/0909.2707)
- [Giuliani–Mastropietro, arXiv:1211.3030](https://ar5iv.arxiv.org/html/1211.3030)
- [Hastings, arXiv:1706.02270](https://ar5iv.labs.arxiv.org/html/1706.02270)
- [Del Vecchio–Fröhlich–Pizzo–Rossi, arXiv:2007.07667](https://arxiv.org/abs/2007.07667v2); [Fröhlich–Pizzo, arXiv:1812.02457](https://arxiv.org/pdf/1812.02457v2)
