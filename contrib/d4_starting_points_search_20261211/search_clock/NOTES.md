Status: WIP (Claude Opus 5.5, 2026-12-11). Nothing here has had human review.

# search_clock: free-fermion, Z4 clock / Ashkin–Teller, ladder and random-structured d = 4 NN searches

All chains: translation-invariant nearest-neighbour Hermitian bond h on (C^4)^⊗L, periodic rings. c = Virasoro
central charge of the assumed IR CFT. Tags: [proved], [numerical], [heuristic].

## 0. Estimators and calibration [numerical]

`clib.py` (uses the sibling `numerics/tools/ed.py` read-only). Casimir c from consecutive ring sizes,
E0(L) = e∞L − πvc/(6L), with v = L(E(k0 ± 2π/L) − E0)/(2π) at the larger size; ring entanglement
S(ℓ) = (c/3) ln[(L/π) sin(πℓ/L)] + b (+ alternating term), all ℓ = 1..L−1, ground state at each L.

(calibration table: section filled below)

## 1. Free fermions at d = 4

**Claim [proved].** A translation-invariant NN chain on (C^4)^⊗L whose bond is quadratic in Jordan–Wigner Majoranas
(4 Majoranas per site, JW string running along the chain, one complex-fermion pair per site) has c ≤ 2, and c = 2 is
attained. More generally, with 2m Majoranas per site (d = 2^m) a NN quadratic chain has c ≤ m = log2 d.

Setup. Site j carries Majoranas g_{j,a}, a = 0..3 (two JW qubits per site; inside one site the string is the first
qubit's Z). Every bilinear g_{j,a} g_{j,b} and g_{j,a} g_{j+1,b} is a local operator on sites j, j+1 because the strings
to the left of site j cancel; the most general such bond is
  H = (i/4) Σ_j [ Σ_ab A_ab g_{j,a} g_{j,b} + 2 Σ_ab B_ab g_{j,a} g_{j+1,b} ],  A real antisymmetric, B real 4×4
(`clib.quad_bond`, 6 + 16 = 22 real parameters before removing basis changes). Its Bloch matrix is the 4×4 Hermitian
h(k) = i(A + B e^{ik} − Bᵀ e^{−ik}), with h(−k) = −h(k)^*.

Argument. (1) z⁴ det h(z), z = e^{ik}, is a polynomial of degree ≤ 8, so det h(k) has at most 8 zeros on the circle
(counted with multiplicity) unless it vanishes identically. (2) Each branch of h(k) crossing zero linearly contributes one
zero; a pair of zeros (k*, −k*) related by h(−k) = −h(k)^* is one chiral complex fermion (chiral c = 1), a self-conjugate
zero at k = 0, π is one chiral Majorana (chiral c = 1/2). In both cases a zero contributes 1/2 to c_L + c_R, so
c_L + c_R = N_0/2 with N_0 the number of zeros. Each branch is periodic, so up- and down-crossings balance and
c_L = c_R = N_0/4 (checked: critical Ising N_0 = 2, XX chain N_0 = 4). Hence c = N_0/4 ≤ 2. Non-linear crossings
(double zeros of one branch) are not CFTs (z = 2 dispersion) and are excluded; det h ≡ 0 means a flat zero band
(exponentially degenerate, no unique CFT). The same count with 2m Majoranas gives degree 4m, c ≤ m.
(3) Number-conserving version: two species, single-particle Bloch matrix 2×2, h(k) = a + b e^{ik} + b† e^{−ik}; z² det is
degree ≤ 4, so ≤ 4 Fermi points, each a chiral Dirac fermion: c = N_F/2 ≤ 2. Two-species (spinful) hopping attains it.
(4) Why not more Majoranas per site: Cl(5) has a 4-dim irrep (five 4×4 gamma matrices), but a JW string would need an
on-site parity anticommuting with all five, and Γ1…Γ5 ∝ 1, so at most 4 mutually anticommuting fermionic Majoranas per
site exist. [heuristic, not proved] "Free fermions in disguise" (frustration-graph / generalized-JW solvable spin models)
could in principle map a d = 4 chain to more Majoranas per cell; a dimension count (the even Clifford algebra on n_M L
Majoranas has irreps of dimension 2^{n_M L/2 − 1} ≤ 4^L) gives n_M ≤ 4 + 2/L per site if the generated algebra acts
faithfully, i.e. the same bound c ≤ 2. We did not check the faithfulness assumption in general.

Explicit c = 2 bonds [proved; numerical checks in `ff.py`, `data/ff.json`]:
* Two-species hopping H = −Σ_{j,s=A,B} (c†_{s,j} c_{s,j+1} + h.c.) − μ Σ n. Majorana form: B = [[0,1,0,0],[−1,0,0,0],
  [0,0,0,1],[0,0,−1,0]], A = μ-dependent. 8 zeros at k = ±k_F (each 4-fold), v = 2 sin k_F, c = 2 for |μ| < 2.
  As a spin bond (site = qubits A,B, JW order A_j B_j A_{j+1} B_{j+1}): c†_{A,j}c_{A,j+1} = σ⁺_{A,j} Z_{B,j} σ⁻_{A,j+1} and
  c†_{B,j}c_{B,j+1} = σ⁺_{B,j} Z_{A,j+1} σ⁻_{B,j+1} (up to signs), i.e. the 4 Pauli strings X_{A,j}Z_{B,j}X_{A,j+1}, Y Z Y, X_{B,j}Z_{A,j+1}X_{B,j+1}, Y Z Y with coefficients ±1/2 (ratio 1), plus −(μ/2)(Z_A+Z_B) per site; 1 real parameter (μ).
  The two decoupled XX legs (no Z strings) are a different spin model with the same c = 2.
* Four critical Majorana strands, H = (i/2) Σ_{j,a} g_{j,a} g_{j+1,a} (B = 1_4, A = 0): h(k) = −2 sin k · 1_4, zeros at
  k = 0, π (each 4-fold), c = 4 × 1/2 = 2.
* Exact free-fermion Casimir check (L = 1002, 2002): c = 2.000 (two-species, μ=0, antiperiodic sector), 2.02 (μ = 0.7,
  incommensurate k_F, shell oscillation), 2.000 (four strands, periodic sector). Random (A, B): 5000 samples gave
  N_0 ∈ {0, 2, 4, 8} (counts 3097, 6, 1810, 87); never more than 8, as the degree bound requires.

Ring boundary conditions [numerical check of a standard fact]. On a periodic spin ring the wrap bond equals the fermion
bilinear times the global fermion parity, so the spin-ring spectrum is (antiperiodic fermions, parity +1) ∪ (periodic
fermions, parity −1) in our parity convention. Verified on the full spectrum at L = 3, 4 and on ground energies at
L = 4..7 for all three bonds (differences ≤ 6e−14). Both sectors are CFT sectors (NS/R-type), so the Casimir c of the
spin ring is that of the fermions; only the small-L shell structure differs (e.g. ED of the two-species bond at L = 6, 10
has an 8-fold degenerate ring ground state, which spoils naive Casimir estimates; this is a finite-size shell effect).

Conclusion for the search: free fermions at d = 4 cap at c = 2 < 3; they cannot be a counterexample, and c cannot grow
with any parameter inside this class.
