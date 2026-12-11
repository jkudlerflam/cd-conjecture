# Reduction: fixed-t spin model ⇒ lattice fermion model (d = 8 family)

**Status: WIP.** December 11, 2026. Workstream `reduction/` of
[the RG-matching folder](../README.md). Tags per CONTRIBUTING.md:
[proved] = complete proof in this file (relying only on results of the
repository marked proved there, which are cited and tagged [read]);
[numerical]; [read]; [recalled] (from memory, paper not opened in this
session); [heuristic]. Nothing here has been independently checked yet.

Setting and notation are those of
[NORMAL_FORM.md](../../d8_microscopic_matching_20261207/NORMAL_FORM.md):
fixed n ≥ 1, M = n+2, cells = wall + M bulk sites, ring of J cells in the
prescribed (selected) wall sector, schedule g = t, λ = t^5, U = t^{-30},
τ = t^12, fixed carrier/weak controls. P_i, Z_i ≤ P_i, d_i, h_i as there;
q_i = 1−P_i ("deep" defect: head or Q wall), p_i = P_i−Z_i ("pin" defect:
head-free, occupied endpoint), N_def = Σ_i (1−Z_i) = Σ_i (p_i+q_i).
H_D = Σ_i (h_i + λ d_i). The κ-norm is that of NORMAL_FORM (sup over cells
of Σ_{X∋i} e^{κ|X|}‖Φ_X‖), ‖·‖ without subscript means κ-norm.

## Summary

1. **Logical degrees of freedom.** In the rotated frame the code is exactly
   ⊗_i Z_i ≅ ⊗_i C^{2^n} (n payload bits per cell; walls and both endpoints
   frozen). Every effective code term conserves the payload number on its
   support, so its Jordan–Wigner (JW) image is a *local* fermion operator; the
   only non-locality is the global closing twist (−1)^{N−1}. The logical model
   is a genuine 1D lattice fermion model with **n** modes per unit cell
   (not n+3). [proved, §1]
2. **The full eight-state chain is not a local fermion chain with fermionic
   payload** (Lemma C): no letter-diagonal Z2 grading making every bond term
   even has the letter 1 odd relative to 0. The wall pair source creates one
   "fermionic" head (X_A or A) and one "bosonic" head (B or X_B). [proved +
   exhaustive check] Consequence: defects cannot be put into a joint local
   Grassmann integral with the payload; they must be integrated at the
   operator level (or as composite even polymers).
3. **Any finite order** (Lemma A): for every K there is a charge-neutral,
   translation-covariant, quasi-local unitary with
   H ≅ Js + H_D + Y_1 + Y_2 + O_K, Y block-diagonal w.r.t. the code, and
   ‖O_K‖_κ ≤ C_{K,n,κ} t^K. [proved, §2] The per-iteration gain is λ = t^5,
   set by the **endpoint pin λd_i**; the U = t^{-30} wall, the degeneracy of
   the h_i excitations and the carrier row-sum bound do not limit it.
4. **Relative local gap** (Lemma D): with O_K dropped, H_bd ≥ Js +
   𝒟*(H_code) + (λ/2) N_def as operators, uniformly in J. Each defect costs
   λ/2 *above the decoded code energy, whatever the code state*. [proved, §3]
5. **Window transfer theorem** (Theorem F): for every K, the free-energy
   density and every low-lying finite-ring eigenvalue of the physical model
   (prescribed wall sector) equal those of the lattice fermion model
   H_code^{(K)} up to C_K t^{2K−5} per cell (+ an explicit e^{−λ/4T} defect
   term). Hence the code model's T² law / conformal tower transfers in the
   window t^{K+3.5} ≪ T ≪ t^{12} (rings J ≪ t^{−(K−8.5)}), for every K.
   [proved, §4, conditional only in that the IR behaviour of H_code^{(K)}
   itself is the literature/numerics workstreams' problem]
6. **Precise obstruction** (§6): removing the lower end of the window, i.e.
   T → 0 or J → ∞ at fixed t. All quoted theorems (DFF(R), Borgs–Kotecký–
   Ueltschi, Yarotsky, Fröhlich–Pizzo/Del Vecchio et al., De Roeck–Salmhofer,
   BHM/Michalakis–Zwolak, ADHH/Yin–Lucas) need a gapped or classical
   (Peierls) low sector or a product/Gaussian reference; here the reference
   is a gapless interacting fermion system and the coupling O_K is not of a
   fermionizable local form jointly with the defects. Exact quasi-local
   block diagonalization (all orders) is not expected to exist [heuristic].

## 1. Logical degrees of freedom and the JW string

**Code space [read + proved].** Z_i projects onto wall P and the head-free
word 0 b_0 … b_{n−1} 0 of cell i (NORMAL_FORM). Hence ran Z_i ≅ C^{2^n} and
ran Z = ⊗_i ran Z_i, an exact tensor product of n two-level systems per cell
in the *rotated* frame (the physical code is its image under the quasi-local
unitary of Lemma A, a dressed code within O(t^5) of the bare words on any
fixed window, cf. LOW_ENERGY.md).

**Evenness [proved].** The physical charge Q = Σ (0,2,−1,1,−1,1,0,1)·letter
is conserved by every bond term [read: AUDIT.md], and every generator in
NORMAL_FORM and in Lemma A below is a sum of local charge-neutral terms
(the maps 𝓛_X, 𝒟_X, Z_X(·)Z_X preserve neutrality since Z_X, P_X, H_{D,X}
commute with Q). A code term k_X = Z_X Y_X Z_X therefore commutes with
Q_X = Σ_{i∈X} Q_i, and on ran Z_X, Q_X = 2N_X with N_X the number of
occupied payload bits in X. So k_X conserves N_X, in particular commutes
with (−1)^{N_X}. With the JW order following the chain (bits of cell 1, then
cell 2, …; walls and pinned endpoints carry no mode), an even operator
supported on the bits of X has JW image supported on the same bits (the
strings cancel pairwise inside X). Terms crossing the JW cut on the ring get
the factor (−1)^{N−1} per transported fermion, i.e. periodic BC for odd N
and antiperiodic for even N. Walls are invisible to the string: in the code
they are frozen P and carry no payload.

So **H_code^{(K)} := Σ_X k_X is a finite-range, U(1)-symmetric,
translation-invariant (period one cell) lattice fermion Hamiltonian with n
orbitals per cell**, in each charge sector with the stated twist. Its
quadratic part is τ times the Bloch symbol e^{ik}T + e^{−ik}T^T + uI + iχJ
[read: NORMAL_FORM], corrected at O(t^14) and higher; it contains every
charge-conserving even term allowed by symmetry at orders ≥ t^14 (E_X is a
genuine two-cell interaction), not only density–density.

**Lemma C (no local fermionization with fermionic payload) [proved].** Let
p: {0,1,A,B,X_A,X_B,P,Q} → Z2 be a grading with p(1) ≠ p(0). Then some
off-diagonal transition of the physical bond is p-odd. *Proof.* Evenness of
the conversion A1↔B0 gives p(A)+p(1) = p(B)+p(0), i.e. p(B) = p(A)+1. The
wall moves 0P↔X_A Q, P0↔QA, PB↔Q0, X_B P↔0Q and switch PA↔PX_A, PB↔PX_B give
p(0)+p(P) = p(X_A)+p(Q) = p(A)+p(Q) and p(P)+p(B) = p(Q)+p(0). Adding,
p(A) = p(B). Contradiction. ∎ The script `grading_check.py` enumerates all
2^8 gradings against the literal `bond.py` transitions plus the chiral
exchange: exactly 8 even gradings exist, all with p(1) = p(0); the
charge-parity grading Q mod 2 is one of them. [numerical: exhaustive]
Conversely, with p(1) = 1, the walk signs σ_s(b) are exactly the fermionic
exchange signs iff p(A) = p(X_A) = 1, p(B) = p(X_B) = 0 (also checked).
Thus inside one cell the heads A, X_A are fermions relative to the payload
and B, X_B bosons, and the wall pair source 00 → −X_A B + X_B A creates one
of each: an odd object out of the even code. Its JW image carries a
semi-infinite string.

Consequences. (i) The full microscopic chain is the JW image of a local
fermion chain only in a grading where the payload letter 1 is *bosonic*
(e.g. charge parity); in that picture the code model is a hard-core boson
model with sign strings and its free-fermion structure is non-local. (ii)
The code model is local-fermionic, but a joint local Grassmann representation
of payload and defects does not exist. A defect excursion that starts and
ends in the code is net even (charge conservation), so integrating it out
yields even, local Grassmann vertices [heuristic: §5]; existing fermionic
cluster-expansion theorems nonetheless do not apply to the full chain as
given.

## 2. Lemma A: block diagonalization to any finite order

**Lemma A [proved].** Fix n, κ > 0, K ≥ 15 and the controls of NORMAL_FORM.
There are C, t_0 > 0 (depending on n, κ, K, controls; not on J ≥ 3) such
that for 0 < t < t_0 a finite product of exponentials of charge-neutral,
translation-covariant (one cell), anti-Hermitian interactions with finite
κ-norm conjugates the physical Hamiltonian in the prescribed wall sector to

  Js(t) + H_D + Y_1 + Y_2 + O,

with, termwise on cell supports X,
- Y_{1,X} P_X = P_X Y_{1,X} = 0, ‖Y_1‖_κ ≤ Cλ;
- [Y_{2,X}, Z_X] = 0, ‖Y_2‖_κ ≤ Cλ²;
- O_X = Z_X O_X(1−Z_X) + (1−Z_X)O_X Z_X, ‖O‖_κ ≤ C t^K.

The code block of Y_2 contains τk̂ + E from NORMAL_FORM, so
H_code^{(K)} = τK_J + ΣE_X|_Z + O(t^15).

*Tools.* (T1) For interactions labelled by sets, with no range assumption,
‖[A,B]‖_{κ'} ≤ (4/(e(κ−κ')))‖A‖_κ‖B‖_κ for κ' < κ. Proof: [A_X,B_Y] ≠ 0
needs X∩Y ≠ ∅ and lives on X∪Y with e^{κ'|X∪Y|} ≤ e^{κ'|X|}e^{κ'|Y|}. If the
marked cell i lies in X, sum over j ∈ X and Y ∋ j: the contribution is
≤ 2Σ_{X∋i}|X|e^{κ'|X|}‖A_X‖ ‖B‖_{κ'} ≤ (2/(e(κ−κ')))‖A‖_κ‖B‖_κ using
|X|e^{−(κ−κ')|X|} ≤ 1/(e(κ−κ')); same for i ∈ Y. Iterating with k equal
steps of size δ/k and k^k/k! ≤ e^k: ‖ad_G^k B‖_{κ−δ}/k! ≤ (4‖G‖_κ/δ)^k ‖B‖_κ.
So e^{ad G}B converges in ‖·‖_{κ−δ} with geometric ratio 4‖G‖_κ/δ.
(T2) Reduced inverse. H_{D,X} = Σ_{i∈X}(h_i+λd_i) commutes with Z_X, P_X,
vanishes on Z_X, equals λd_X ≥ λ on P_X − Z_X (h_X P_X = 0, d_i ≥ P_i−Z_i
[read]) and is ≥ 1/2 on 1−P_X (h_X ≥ ½(1−P_X) [read], λd_X ≥ 0, commuting).
Let r_X be its inverse on 1−Z_X. For the off-diagonal part T of a term on X
put G_X = r_X T Z_X − Z_X T r_X. Since H_{D,X^c} commutes with G_X,
[G_X, H_D] = −T. Split G_X = G^p_X + G^q_X according to r_X(P_X−Z_X) and
r_X(1−P_X): ‖G^p‖ ≤ 2‖T^p‖/λ, ‖G^q‖ ≤ 4‖T^q‖, where T^p, T^q are the
Z↔(P−Z) and Z↔(1−P) blocks. G^p_X = P_X G^p_X P_X.
(T3) If W_Y annihilates P_Y on both sides then so does [G^p_X, W_Y] on
P_{X∪Y}: P_Y = P_{X∩Y}P_{Y∖X} commutes with G^p_X (P_{X∩Y}G^p_X = G^p_X =
G^p_X P_{X∩Y} because P_X ≤ P_{X∩Y}; P_{Y∖X} has disjoint support), so
G^p_X W_Y P_{X∪Y} = G^p_X W_Y P_Y P_{X∖Y} = 0 and likewise on the left.
(T4) e^{ad G}H_D = H_D − Σ_{k≥1} ad_G^{k−1}(O)/k! when ad_G H_D = −O, so
the U-sized norm of H_D never enters.

*Proof.* Base case: NORMAL_FORM (1)–(2) [read, proved there] for κ_0 = 2κ.
Put Y_1 = λA, Y_2 = λ²B + τk̂ + E + Σ_X 𝒟_X R_X, O = Σ_X (R_X − 𝒟_X R_X),
with 𝒟_X the Z_X-pinching. Then ‖Y_1‖ ≤ Cλ, ‖Y_2‖ ≤ Cλ², ‖O‖ ≤ Cλ³ = Ct^15.
Inductive step at norm κ_j with ‖O‖ =: ε ≤ λ³: build G from O by (T2),
‖G‖ ≤ Cε/λ ≤ Cλ², and conjugate. By (T4) the H_D-terms cancel O exactly. The
new terms are ad_G^k(Y_1), ad_G^k(Y_2), ad_G^k(O) (k ≥ 1). By (T1) with
δ = κ/(m+1):
- ad_{G^p}-words acting on Y_1 annihilate P (T3): they are new Y_1-type
  terms of norm ≤ Cε, preserving ‖Y_1‖ ≤ C'λ;
- any word containing G^q acting on Y_1: ≤ C‖G^q‖λ ≤ Cλε;
- words acting on Y_2: ≤ C(ε/λ)λ² = Cλε;
- words acting on O: ≤ C(ε/λ)ε ≤ Cλε (ε ≤ λ²).
Pinch every new term by 𝒟_X on its support: diagonal parts go into Y_2
(norm ≤ Cλε ≪ λ²), the Y_1-type terms stay in Y_1 (they commute with Z_X),
the off-diagonal remainder is the new O with ‖O‖_{κ_{j+1}} ≤ C_j λ ε. After
m = ⌈(K−15)/5⌉ steps, ‖O‖_{κ} ≤ C t^{15+5m} ≤ C t^K. Charge neutrality and
translation covariance are preserved by every map used; all bounds are
sup-over-cells norms, hence J-uniform (on rings, supports are cell sets; the
same estimates hold). ∎

Remarks. (a) To get a *finite-range* H_code^{(K)}, move terms with
|X| > R_K = ⌈K log(1/t)/ (κ/2)⌉ into the remainder (κ/2-norm ≤ t^K); the
range grows like K log(1/t) at fixed t. (b) **Which step limits the order:**
the gain per iteration is ‖G^p‖·‖Y_2‖ ∼ (ε/λ)·λ² and ‖G^q‖·‖Y_1‖ ∼ ε·λ,
both λ = t^5. The binding gap is the endpoint pin (t^5); the U-wall step has
expansion parameter √(λ/U) = t^{17.5} and the O(1)-gapped head sector costs
λ only because Y_1 ∼ λ. Degenerate h_i-excitations are harmless (only the
code-vs-rest gap enters); the row-sum bound only supplies h_i ≥ ½(1−P_i).
(c) **All orders.** The constants grow like (Cm)^m (κ is split m times); the
optimal truncation m ∼ c t^{−5}/log gives a heuristic remainder
exp(−c t^{−5}) per cell, in line with Abanin–De Roeck–Ho–Huveneers (CMP
2017) and Yin–Lucas (PRL 2023) [recalled]. An exactly block-diagonalizing
quasi-local unitary would make N_def-sector projections exact quasi-local
conservation laws at all energy densities; for a generic non-integrable chain
this is not expected (prethermal, not exact, conservation) [heuristic].

## 3. Lemma D: relative local gap

Let H_bd = Js + H_D + Y_1 + Y_2 (Lemma A without O). Write
Y_{2,X} = k̂_X + Ỹ_X with k̂_X = Z_X Y_{2,X} Z_X and Ỹ_X annihilating Z_X on
both sides; k_X = k̂_X on ran Z_X, H_code = Σ_X k_X. Let 𝒟* be the unital
completely positive lift of LOW_ENERGY.md: 𝒟_i*(a) = Z_i a Z_i +
⟨Ω_i|a|Ω_i⟩(1−Z_i), tensorized. [read]

**Lemma D [proved].** For t < t_0(K,n): H_bd ≥ Js + 𝒟*(H_code) + (λ/2) N_def.

*Proof.* H_bd − Js − 𝒟*(H_code) = H_D + Y_1 + Σ_X Ỹ_X − Σ_X(𝒟*(k_X) − k̂_X).
𝒟*(k_X) commutes with every Z_i and equals k̂_X on ran Z_X, so the last
bracket annihilates Z_X on both sides with norm ≤ 2‖k_X‖. An operator a
annihilating Z_X (resp. P_X) on both sides obeys a ≥ −‖a‖(1−Z_X) ≥
−‖a‖Σ_{i∈X}(p_i+q_i) (resp. ≥ −‖a‖Σ_{i∈X} q_i), since the cell projections
commute. Summing, with ‖·‖_0 ≤ ‖·‖_κ:
H_bd − Js − 𝒟*(H_code) ≥ Σ_i[(½ − Cλ − Cλ²) q_i + (λ − Cλ² − Ct^{12}) p_i]
≥ (λ/2)N_def, using H_D ≥ Σ_i(½q_i + λp_i). ∎

Consequences [proved]: 𝒟*(H_code) ≥ e_code := inf σ(H_code), so
H_bd ≥ Js + e_code + (λ/2)N_def; every eigenvector of H_bd below
Js + e_code + λ/2 lies in ran Z, where H_bd = Js + H_code. **The spectrum of
H_bd in [Js+e_code, Js+e_code+λ/2) is exactly that of the lattice fermion
model H_code (with JW twist), for every J.** Moreover 𝒟*(H_code) commutes
with N_def and on the sector with defect set S acts as the compression
H_code[S] of H_code by Ω_S (Cauchy interlacing applies).

## 4. Theorem F: transfer in a window, for every K

Let H be the physical Hamiltonian in the prescribed wall sector (unitarily
equivalent to H_bd + O with O = O_K of Lemma A), f = −(TJ)^{-1} log Tr e^{−H/T},
f_code^{(K)} the same for H_code^{(K)} on the code of J cells, and
e_j(·) the j-th eigenvalue.

**Theorem F [proved].** For t < t_0(K,n), all J ≥ 3, T > 0, and all j with
e_j(H_code) < e_code + λ/8:
(i) |e_j(H) − Js − e_j(H_code^{(K)})| ≤ C_K J t^{2K−5};
(ii) −C_K t^{2K−5} − T log(1 + 8^{n+3}e^{−λ/(4T)}) ≤ f − s − f_code^{(K)} ≤ 0.

*Proof.* Local Schur bound: for u = (1−Z_X)O_X Z_X and a > 0,
0 ≤ (√a u − a^{−1/2}(1−Z_X))*(…) gives O_X = u + u* ≥ −a‖O_X‖² −
a^{−1}(1−Z_X). Taking a = 4‖O‖_κ/(λ‖O_X‖) termwise and summing,
O ≥ −(4J‖O‖_κ²/λ) − (λ/4)N_def. With Lemma D,
H ≅ H_bd + O ≥ Js + 𝒟*(H_code) + (λ/4)N_def − C J t^{2K}/λ =: B.
Upper bounds: for ψ ∈ ran Z, ⟨ψ,(H_bd+O)ψ⟩ = Js + ⟨ψ,H_codeψ⟩ because O is
off-diagonal; min–max gives e_j(H) ≤ Js + e_j(H_code), and the Gibbs
variational principle with the code Gibbs state gives f ≤ s + f_code.
Lower bounds: B commutes with N_def; on sectors S ≠ ∅, B ≥ Js + e_code +
λ/4 − CJt^{2K}/λ, so the eigenvalues of B below that threshold are those of
Js + H_code − CJt^{2K}/λ; operator monotonicity of eigenvalues gives (i).
For (ii), Tr e^{−B/T} = e^{(…)/T} Σ_S e^{−λ|S|/(4T)} dim(defect space)^{|S|}…
≤ e^{(…)/T} Tr e^{−H_code/T}(1 + 8^{n+3}e^{−λ/(4T)})^J using interlacing
Tr e^{−H_code[S]/T} ≤ Tr e^{−H_code/T}, and A ≥ B ⇒ Tr e^{−A/T} ≤ Tr e^{−B/T}. ∎

*Reading.* Suppose (literature/numerics workstreams) H_code^{(K)} — a genuine
lattice fermion model with coupling O(t²) relative to its band — is a
multichannel Luttinger liquid with f_code(T) − f_code(0) ≈ −(π/12)T²Σ_a|v_a|^{−1}
and finite-ring tower spacing ∼ v/J, v ∼ t^{12}. Then the physical model shows
the same T² coefficient for t^{K+3.5} ≪ T ≪ t^{12} and the same conformal
tower for J ≪ t^{−(K−8.5)}, **for every fixed K**. Both windows open up
arbitrarily (in log scale) as K grows but never reach T = 0 or J = ∞ at
fixed t. (Other wall sectors are excluded only for ground energies by
uniform_walls; their entropy at T > 0 is not controlled here.)

## 5. Euclidean integration of the defects (items 3–4)

What one needs: a representation of Tr e^{−βH} (and generating functional
with code-local sources) as a Grassmann integral over the code with an
effective action S_code^{(K)} + V_def, where V_def is a convergent sum of
local even vertices produced by defect excursions, with kernels bounded
uniformly in β, J.

Heuristic picture [heuristic]. Defects are only created from the code by O
(size t^K). Lemma D says a defect costs ≥ λ/2 relative to the decoded code
energy. Expanding a defect's propagation in its couplings to the code
(Y_1 ∼ λ against gap ½ for deep defects; Ỹ ∼ λ² against gap λ for pin
defects; code terms touching the defect ∼ t^{12} against λ) gives geometric
series with ratio O(t^5) per insertion, kernels ≲ (Cλ)^m e^{−λΔτ/2}. Hence
**retarded kernels exist only through O, are of size t^{2K}/λ, and decay in
imaginary time at rate ≥ λ/2 = t^5/2, i.e. t^{−7} in code time units**:
effectively instantaneous on the code scale. The code dynamics inside a
defect window can be handled perturbatively in Grassmann form ((t^{12}s)^m/m!
against e^{−λs/2}), so Araki-type imaginary-time locality (only valid for
s ≲ t^{−12}) is not needed there. By Lemma C each excursion is net even, so
its activity is an even local Grassmann functional.

Known theorems and what fails [recalled unless stated]:
- Datta–Fernández–Fröhlich(–Rey-Bellet) 1996 and Borgs–Kotecký–Ueltschi
  1996: finite-order local SW, then quantum Pirogov–Sinai. Requires the
  effective Hamiltonian at the stopping order to be classical with a Peierls
  condition. Here it is H_code: quantum and gapless. Fails.
- Yarotsky 2005/2006, Fröhlich–Pizzo 2020 and Del Vecchio–Fröhlich–Pizzo–
  Rossi (Lie–Schwinger block diagonalization): convergent block
  diagonalization for on-site gapped H_0 with a gapped (unique or
  finitely degenerate, gapped effective) low sector. Here the low sector has
  extensive degeneracy lifted into a gapless band. Fails.
- De Roeck–Salmhofer 2019: interacting fermions with a gapped quadratic
  part. Fails: gapless and not fermionic jointly (Lemma C).
- Bravyi–Hastings–Michalakis, Michalakis–Zwolak, Bachmann et al.: gap
  stability under local perturbations, need a gapped ground state with local
  topological order / local gap. Fails.
- Abanin–De Roeck–Ho–Huveneers 2017, Yin–Lucas 2023: quasi-local
  block diagonalization to exp-small error (prethermalization) — gives
  Lemma A with an exp(−c t^{−5})-type remainder (H_D would need adapting:
  only d_i has integer spectrum), still nonzero.
- Mastropietro et al. multichannel/lattice Luttinger theorems
  (Benfatto–Falco–Mastropietro, Porta–Scola–Singh 2025, Antinucci–
  Mastropietro–Porta): apply to a local fermion lattice model — i.e. to
  H_code^{(K)} (see the literature workstream), not to the full chain.
- Brydges–Yau (1990) polymer-plus-massless-field RG is the structural
  template (local polymer activities on a gapless reference), but for bosons.

## 6. The precise remaining obstruction

Everything above is uniform in J and β **except** the remainder O_K:
local, Z-off-diagonal, ‖O_K‖_κ ≤ C_K t^K, extensive in total norm. The missing
statement is:

> **(Missing Lemma E.)** For some K, the Euclidean generating functional of
> H_bd + O_K at fixed small t admits a representation
> ∫ dμ_{code}(ψ) exp(−V^{(K)}(ψ) − V_def(ψ) + sources), where V^{(K)} is the
> Grassmann form of H_code^{(K)} and V_def is a sum of local even polymer
> activities supported on spacetime regions γ, with kernel norms
> ≤ (C t^{2K}/λ)·e^{−c|γ|} uniformly in β, J.

Why it is not covered: (a) the reference measure is the interacting,
gapless code, not a product or Gaussian measure, so Kotecký–Preiss with
operator-norm activities cannot be used (code correlations decay only as
powers); (b) defect states admit no local fermionic grading with fermionic
payload (Lemma C), so the defect windows must be treated as spin-valued
holes in a Grassmann spacetime with dynamical boundaries — a mixed
representation that, to our knowledge, has not been constructed [recalled:
absence in the literature not verified]; (c) the operator-level alternatives
are blocked: the exact Feshbach–Schur map F(z) = Js + H_code −
Z O (Z^⊥H_bdZ^⊥ − z)^{−1} O Z is well defined and isospectral for
z < Js + e_code + λ/2 by Lemma D [proved], but its correction is
energy-dependent through the global code dynamics and is not known to be a
sum of local terms; expanding it with Araki's 1D imaginary-time bound works
only up to times ∼ t^{−12}, leaving an extensive e^{−ct^{−7}}-type error.
Given Lemma E, the fixed-t infrared problem reduces exactly to an RG for the
lattice fermion model H_code^{(K)} + V_def, which has the structure required
in item 4: one-cell translation invariance, finite range (≤ R_K ∼ K log 1/t)
plus exponentially decaying tails, exact U(1), n orbitals per cell, JW twist
(−1)^{N−1}, density–density resonant quartics and possible irrelevant
resonant 6-body terms under the pair-sum hypothesis [read: INFRARED.md], and
retarded vertices of size t^{2K−5} with decay rate ≥ λ/2. One further
point the RG must handle [read: INFRARED.md]: the quadratic part receives
O(t^{14}) (and V_def) corrections that move all 2F Fermi points, and there is
only one physical chemical-potential-like control; the counterterm inversion
(bare ↔ renormalized dispersion) is finite-dimensional but must be done.

## Reproducing

`python3 grading_check.py > grading_check.json` (standard library + repo
`bond.py`; < 1 s). Output: the 8 even letter-diagonal gradings, none with
p(1) ≠ p(0); the unique statistics grading with p(1) = 1.

## Provenance

Reduction workstream, Claude Opus 5.5 subagent, December 11, 2026.
No independent check yet; Lemmas A, D and Theorem F should go to the
adversary workstream.
