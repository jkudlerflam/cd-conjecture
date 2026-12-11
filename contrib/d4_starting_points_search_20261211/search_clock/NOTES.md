Status: done for this session (Claude Opus 5.5, 2026-12-11; results numerical and provisional unless tagged [proved]). Nothing here has had human review.

# search_clock: free-fermion, Z4 clock / Ashkin–Teller, ladder and random-structured d = 4 NN searches

All chains: translation-invariant nearest-neighbour Hermitian bond h on (C^4)^⊗L, periodic rings. c = Virasoro
central charge of the assumed IR CFT. Tags: [proved], [numerical], [heuristic].

## 0. Estimators and calibration [numerical]

`clib.py` (uses the sibling `numerics/tools/ed.py` read-only). Casimir c from consecutive ring sizes,
E0(L) = e∞L − πvc/(6L), with v = L(E(k0 ± 2π/L) − E0)/(2π) at the larger size; ring entanglement
S(ℓ) = (c/3) ln[(L/π) sin(πℓ/L)] + b (+ alternating term), all ℓ = 1..L−1, ground state at each L.

Calibration (ring ED, all momenta; `calib.py`, `data/calib_*.json`, `data/scan_at_line.jsonl`, `data/su4sec_su4.json`):

| model (d = 4 bond) | exact c | c_cas(6,8) | c_cas(8,10) | c_ent L = 6 / 8 / 10 |
|---|---|---|---|---|
| two decoupled XX legs | 2 | 2.159 | 2.095 | 2.248 / 2.193 / 2.160 |
| two decoupled critical Ising (AT λ = 0) | 1 | 0.921 | 0.908 | 1.033 / 1.026 / 1.021 |
| 4-state Potts (AT λ = 1, marginal log corrections) | 1 | 0.908 | 0.896 | 1.046 / 1.038 / 1.032 |
| AT self-dual λ = −0.7, −0.4, 0.4, 1/√2 (FZ Z4 parafermion) | 1 | 1.030, 0.959, 0.918, 0.913 | – | L=8: 1.052, 1.030, 1.029, 1.034 |
| SU(4) ULS swap chain (L ≡ 0 mod 4; sizes 4, 8, 12) | 3 | c_cas(4,8) = 3.62 | c_cas(8,12): see §3 | L = 8 / 12: 3.493 / 3.419 |
| two-species free hopping (JW, c = 2) | 2 | shell-degenerate GS at L = 6, 10 (unusable) | – | 2.269 / 2.193 / 2.169 |

Errors: Casimir from (6,8)/(8,10) is −8 to −10 % at c = 1 and +5 to +8 % at c = 2; ring entanglement over-reads by
+3 % (c = 1), +10 % (c = 2) and +14 to +16 % (c = 3) at L = 8, shrinking slowly with L. So at these sizes
c_ent ≈ 3.5 is what c = 3 looks like and a c_ent reading must exceed ≈ 3.6 at L = 8 before it hints at c > 3.
Known fakes seen: (i) degenerate/shell ground states (free fermions, SU(4) at L ≢ 0 mod 4) give c_cas of ±10 or
worse; (ii) with two modes of different velocity, Casimir divided by the smaller velocity over-reads (two XX legs
with rung ZZ: c_cas rises 2.34 → 2.61 with J_z while c_ent falls 2.19 → 1.87); (iii) small v with v8/v6 far from 1
(quadratic dispersion, ferromagnets) gives c_cas up to 60. The optimizer score (§4) rejects all three.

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

## 2. Z4 clock, chiral clock, Ashkin–Teller [numerical, L = 6, 8]

Bond (`clib.clock_bond`): H = −Σ_j Σ_{m=1..3} [α_m (σ_j^† σ_{j+1})^m + β_m τ_j^m], α_3 = ᾱ_1, β_3 = β̄_1.
Ashkin–Teller self-dual line: α = β = (1, λ, 1) (`at_bond`); 4-state Potts at λ = 1, two Ising at λ = 0, the
Fateev–Zamolodchikov Z4 parafermion point at λ = 1/√2. Chiral clock: α = (e^{iφ}, λ, e^{−iφ}), β = f(1, λ, 1).

* AT line λ ∈ {−0.7, −0.4, 0, 0.4, 1/√2, 1}: c_cas(6,8) = 0.91–1.03, c_ent(8) = 1.03–1.05, unique GS, spin field
  x = 0.114–0.128 (exact 1/8), polarization x falling from 0.51 (λ = −0.7) to 0.15 (λ = 1/√2) as the orbifold
  radius should. c = 1 everywhere on the line, as known.
* Chiral clock, 18 points (λ ∈ {0, 1/√2}, φ ∈ {π/16, π/8, π/4}, f ∈ {0.7, 1, 1.4}): all c_ent(8) ≤ 1.26; the largest
  readings (≈ 1.0–1.26) sit on or near the self-dual line f = 1 or in the incommensurate region at φ = π/4; nothing
  near 1.5. (`data/scan_chiral.jsonl`)
* Random real Z4-symmetric bonds + evolutionary search: see §4.

Heuristic expectation [heuristic]: a single Z4 clock variable carries at most an orbifold/compact boson plus Ising
sectors; multicritical points of these families known in the literature (AT/Potts endpoint, KT endpoint, Lifshitz
points of the chiral clock) all have c ≤ 3/2. Nothing in our scans contradicts that; we did not locate a c = 3/2 point.

## 3. Ladders (site = two qubits A, B) and SU(4)-type U(1)^3 chains

### 3a. Two XXZ legs + inter-leg couplings [numerical, L = 6, 8]

`families.gen_ladder` (legs xxz(1, D) = (XX+YY+D ZZ)/4, D ∈ {0, 0.5}):

| coupling | c_cas(6,8) | c_ent(6/8) | reading |
|---|---|---|---|
| none (two XX legs, calibration) | 2.16 | 2.25 / 2.19 | c = 2 |
| rung ZZ J_z/4, J_z = 0.5, 1, 2 (D = 0) | 2.34, 2.54, 2.61 | 2.19, 2.16, 1.87 (L=8) | c ≤ 2; c_cas inflated by two velocities (fake rise) |
| rung ZZ, D = 0.5, J_z = 0.5, 1, 2 | 2.23, 2.00, 1.11 | 2.17, 1.99, 1.33 | 2 → relative mode gapping out |
| plaquette J_p Z Z Z Z/16, J_p = 0.5, 1 | 2.14–2.22 | 2.20–2.21 | c = 2 (marginal) |
| rung XX+YY 0.2/4 (U(1) only) | 1.57 | 1.62 | relative mode gaps → c → 1 |

No point exceeds the c = 2 calibration reading. Rung couplings either leave c = 2 or gap the antisymmetric mode.

### 3b. SU(4) neighbourhood: anisotropic SU(4) exchange (U(1)^3) and Kugel–Khomskii (SU(2)×SU(2))

`families.su4_xxz(Δ)`: h = Σ_{a≠b} E^{ab}⊗E^{ba} + Δ Σ_a E^{aa}⊗E^{aa} (Δ = 1 is the swap, c = 3). 2 literal operator
families, 1 real parameter, coefficient ratio max(1, |Δ|).
At L = 8 (sizes 6 are SU(4)-frustrated and unusable): c_ent(8) = 3.65, 3.54, 3.50, 3.49, 3.49, 3.49, 3.51 for
Δ = −0.5, 0, 0.5, 0.8, 1, 1.2, 2, vs 3.49 at the exact SU(4) point; L·gap(8) = 2.3–7.4. Sector runs at L = 4, 8, 12
(fixed n_0 = L/4): see the table in §5. Expected [heuristic]: Δ couples to the Cartan current–current operator of
SU(4)_1, marginal; for Δ < 1 a line of c = 3 (three compact bosons, U(1)^3), for Δ > 1 marginally relevant (gap
exponentially small, invisible at these sizes). So c = 3 is not an isolated point at d = 4, but nothing here exceeds 3.

Kugel–Khomskii ladder 4(S_A·S_A' + a)(S_B·S_B' + b) with XXZ anisotropy D (`families.kk`): a = b = 1/4, D = 1 is
the swap. a = b = 1, any D: c_cas 1.2–2.0, c_ent ≈ 2.1–2.3 (c ≈ 2). a = b = 1/2: ground-state momentum changes with L,
c_ent ≈ 2.9–3.4, c_cas negative: not resolvable at L ≤ 8. (SU(2)-invariant cases are the search_su2 workstream's.)

### 3c. Two copies of the project's d = 2 c ≈ 2 candidate, and range-3 sublattice doubling [proved identities]

`cand2x.py`: with the four-term qubit bond b = ((1+δ)/2) X⊗Y + ((1−δ)/2) Y⊗X + Z⊗Z − (h/2)(Z⊗1 + 1⊗Z), δ = 3/16,
h = 1.783, the d = 4 bond h4 = b_{A_j A_{j+1}} + b_{B_j B_{j+1}} has 10 Pauli strings
(IX|IY 0.59375, IY|IX 0.40625, XI|YI 0.59375, YI|XI 0.40625, IZ|IZ 1, ZI|ZI 1, and −0.8915 on each of IZ|II, ZI|II,
II|IZ, II|ZI; order A_j B_j | A_{j+1} B_{j+1}); 2 real parameters (δ, h); max/min nonzero coefficient ratio 2.46.
Checks: ring ground energy = 2 × qubit-ring ground energy at L = 4, 6 (to 1e−12); and the full spectrum of the d = 4
ring at L = 4 equals that of the 8-qubit range-3 ring H = Σ_i b_{i,i+2} (max diff 4e−14), so range-3 sublattice
doubling (qubit_range3_20261210 item 4) is literally this decoupled ladder after blocking.

What this means: the d = 4 chain is two decoupled copies, so every estimator gives exactly 2 × (the qubit chain's
value) and c(h4) = 2 c(b) exactly. If the d = 2 candidate has c = 2 in the IR, h4 has c = 4 > 3 and is a d = 4
counterexample; if not, not. It is **not new evidence**: it carries every assumption of the d = 2 candidate (charge
locking beyond L ≈ 10^4, operator identification, convergence), and it adds nothing a d = 2 counterexample would not
already give. It does show the d = 4 bound is not independent of the d = 2 question: c ≤ 3 at d = 4 already requires
c ≤ 3/2 for every NN qubit chain (by the decoupled-copies construction, which keeps d = 2·2 = 4). Small-ring ED of the
d = 2 candidate is meaningless (dilute gas, needs L ≥ 128), so we did not compute c for it here.

## 4. Random-structured search with a fake-resistant score [numerical, L = 6, 8, 10]

`opt.py CLASS SEED NSAMPLE NSTEP`: real (time-reversal) bonds, traceless, Frobenius norm 4, in a symmetry class
(u1u1: conserves n_A and n_B separately; z4: commutes with τ⊗τ; real: none). Starting pool = seeds (two XX legs,
SU(4) swap; Potts, two Ising) with random in-class perturbations of size 0, 0.3, 0.6, plus random bonds; then a
(1+1) evolution strategy with 1/5-rule step size from the best two. Score = min(c_cas(6,8), c_ent(8)), demoted by 2
unless: unique GS at L = 6 and 8, v8 > 0.05, 0.8 < v8/v6 < 1.25 (linear dispersion), |c_cas − c_ent| < 0.35.

CPU was shared with two other agents, so the runs are small (≈ 30 s per evaluation under load):

| class | evaluations | best accepted score | what it is |
|---|---|---|---|
| u1u1 | 15 (6 seeded, 9 random) | 2.20 (two XX legs + 0.3 random U(1)×U(1) perturbation: c_cas 2.41, c_ent(8) 2.20) | c = 2 within calibration (two XX legs read 2.16 / 2.19) |
| z4 | 16 random/seeded + 20 ES steps (no improvement) | 1.70 (random bond "rand1": c_cas(6,8) 1.99, c_ent(8) 1.70) | **rejected at L = 10**: c_cas(8,10) = 1.09, c_ent 1.85 → 1.70 → 1.55 (L = 6, 8, 10), L·gap 1.43 → 0.69 → 0.49 with a level at x = 0.06: flowing to an ordered/c ≤ 1 state |

Rejected fakes found by the random sampler (all caught by the score): SU(4) + perturbation c_cas = 7.2 with v8/v6 = 0.76;
random u1u1 bond c_cas = 2.98 with c_ent = 1.34; random z4 bond c_cas = 62.6 with v8 = 0.11 and a doubly degenerate
GS. Random bonds in either class are mostly gapped or c ≤ 1. Nothing robustly exceeds c ≈ 2 except the SU(4)
neighbourhood (§3b), and nothing exceeds 3. This sample is far too small to say anything about measure; it is a
screen of the obvious neighbourhoods, not a search of the 16×16 bond space.

## 5. Top points by c (all [numerical] unless tagged)

| # | bond | c reading | sizes / method | status |
|---|---|---|---|---|
| 1 | SU(4) swap (calibration) | c_cas(8,12) 3.18, c_ent(12) 3.42, v(12) 1.561 (exact π/2) | ring ED L = 4, 8, 12 (n_0 = L/4 sector) | c = 3 exact (known) |
| 2 | anisotropic SU(4), Δ = 0.5 (`su4_xxz(0.5)`) | c_cas(8,12) 3.16, c_ent(12) 3.42, v 1.38; first excitations at x = 1.00, 1.01 | ring ED L = 4, 8, 12 | c = 3 (agrees with SU(4) to < 1 %); heuristic: c = 3 line for Δ < 1 |
| 3 | anisotropic SU(4), Δ ∈ [−0.5, 2] | c_ent(8) 3.49–3.65 (SU(4): 3.49) | ring ED L = 8 only | consistent with 3; Δ = −0.5 reads 3.65 (+5 % over SU(4)) — needs L = 12; Δ > 1 expected marginally gapped |
| 4 | two decoupled copies of the d = 2 four-term candidate (§3c) | c = 2 × c(d = 2 candidate) exactly; ≈ 4 if the candidate holds | identity [proved], c inherited | conditional on the d = 2 candidate; not new evidence |
| 5 | two XX/XXZ legs ± plaquette or weak rung ZZ; free-fermion two-species hopping | c = 2 (c_cas 2.1–2.2, c_ent 2.2; free fermions exact) | ED L = 6, 8, 10; Bloch exact | c = 2 |

No family showed c rising with a parameter. The only apparent rise (two XX legs + rung ZZ, c_cas 2.34 → 2.61) is
the two-velocity Casimir artefact; c_ent falls over the same range.

## 6. Next steps

* L = 12 for su4_xxz at Δ = 0, −0.5 (was running at the end of the session: `su4sec.py D0`), and the Perk–Schultz
  point (`su4sec.py PS_pi3`); iDMRG finite-entanglement scaling at Δ = 0.5 to confirm the c = 3 line with a
  boundary-free estimator.
* Multicritical points of the SU(4)/U(1)^3 family with an extra coupling (e.g. Δ plus a rung term that splits the
  four states 2+2): the only place at d = 4 where these screens see c ≥ 3; any c > 3 would have to come from extra
  gapless degrees of freedom on top of SU(4)_1, and d = 4 has no room left (all four states are used by SU(4)_1).
* Larger random/ES runs in the "real" class seeded at the SU(4) point with L = 8, 12 sizes (L = 6 is frustrated).
