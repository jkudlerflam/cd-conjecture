# Skeptic review: range-3 qubit claims C1-C4

Claude Opus 5.5 (independent skeptic agent), for Sal Pace, 2026-12-10.
Every claim was re-derived by hand and re-computed with my own scripts in this folder (numpy/scipy only). No script from
the audited folders was used to produce any number here. Run each script from any directory with `python3 <script>`;
each takes under 10 minutes (c1_c3_checks.py is the slowest, about 8 minutes with dense matrices).

## Summary of verdicts

| Claim | Verdict | Corrected statement, one line |
|---|---|---|
| C1 blocking | **confirmed, with precisions** | Range r (r consecutive qubits) blocks with b = r-1 qubits per site into an exactly one-block-invariant NN chain at d = 2^(r-1). The operator is identical on open chains and on rings with b dividing L. Pure vacua and c are identical. Odd qubit rings have no block counterpart. One-qubit translation survives as an extra non-on-site symmetry T with T^b = block translation. |
| C2 free-fermion bound | **confirmed, with a counting correction** | A JW-quadratic qubit chain with terms on r consecutive sites has c <= r-1, and the bound is attained. Here c = N/4, where N counts the unit-circle zeros of det h(k) **with multiplicity**, not its sign changes. REPORT §9.134's "c <= r" takes r to be the endpoint separation, so it is the same bound. |
| C3 sublattice doubling | **confirmed, with corrections on rings** | sum_i h_{i,i+2} is two decoupled parent chains on the infinite line and on even rings (L/2 sites each). On odd rings it is ONE parent ring of L sites, the Z2 permutation-twisted sector, where the Casimir energy reads c/2, not 2c. c = 2c(h); at range r, c = (r-1)c(h). This stays bounded at fixed range. |
| C4 compiler proof | **proof confirmed; one wrong README sentence; one missing hypothesis** | Lemmas 1-3 and the gap theorem are correct. The proof also needs L >= 2l, that is N >= 2. In the README "Claim", "exists at one fixed range iff at fixed d <= 8" is wrong in the "only if" direction. |

## Prior coverage in the repo (avoid duplication)

- **C1**: `contrib/counterexample_search/README.md` (section "Analytic constructions", line ~81) says: "Blocking the known c = 3/2 and 2
  range-3 qubit chains lands at d = 4." I found no written general statement (range r -> d = 2^(r-1), with the ring and vacuum
  precisions). `codex/work_C169/PROOF.md` §3 (REPORT §9.134, "Blocking, any block size") answers the converse question,
  when a blocked chain is a d=2 NN chain, and does not cover C1.
- **C2**: already proved twice.
  - `contrib/unbounded_minimality_20261128/audit/FREE_RANGE.md`: q orbitals per site, fermionic displacement R, c = N/4 <= qR,
    sharp. It already handles the multiplicity convention, the k/-k Nambu duplication, pairing and the identity tilt.
    For qubits q = 1 and R = r-1, so c <= r-1.
  - REPORT §9.134 / `codex/work_C169/PROOF.md` §5.1: "At range r the corner block is 2r x 2r ... c <= r, attained by
    Titvinidze–Japaridze at r = 2". There r is the **endpoint separation**: r = 1 is nearest neighbour with c <= 1, and TJ is
    the three-site chain at r = 2. So "c <= r" there equals "c <= r-1" with r = number of consecutive sites. No conflict.
    C169 §5.3 also gives the TJ Fermi-point condition.
  - New here: an explicit numerical census at ranges 3 and 4, and the sign-change pitfall described below.
- **C3**: I found no earlier statement of the next-nearest doubling lemma. Related: REPORT C126 (line ~1454) computes the
  Z_N permutation-twist energy E_{NL} - N E_L, which is the odd-ring effect below. Two decoupled XX chains appear in many
  places as a c = 2 calibration control (REPORT lines ~296, 1146, 1161, 1694), never as this one-site-invariant
  next-nearest chain.
- **C4**: no independent review existed before this one.

## C1 blocking: confirmed with precisions

**Proof.** Use blocks B_j = {bj, ..., bj+b-1}. A window of r consecutive qubits starting at bj+s (0 <= s < b) ends at
bj+s+r-1. It lies in B_j ∪ B_{j+1} for every s iff (b-1)+(r-1) <= 2b-1, that is b >= r-1. So b = r-1 and d = 2^(r-1); at
range 3, b = 2 and d = 4. The block bond h^(4)_{j,j+1} collects the b windows that start in B_j. It is the same for every j,
so the blocked chain is in the Latorre–Sierra class: NN, one-block invariant, with any on-site terms absorbed into the bond.

- **Open chains**, L = bN qubits. The qubit windows start at 0..L-r = b(N-1)-1, which are exactly the windows starting in
  B_0..B_{N-2}. So the open qubit chain IS the open block chain with uniform bonds, with no boundary correction.
  `c1_c3_checks.py` checks this as an operator identity (L = 10, difference 4e-15). If b does not divide L, the leftover
  qubits give a boundary term, which does not matter for c.
- **Rings**: the qubit ring with L = bN is exactly the block ring with N sites. Spectra agree to 1e-13 for random complex
  range-3 terms at L = 6 and 8. Rings with b ∤ L (odd L at range 3) have no block counterpart. Any ring reading of c must
  use b | L, and a period-p qubit vacuum needs lcm(p, b) | L anyway.
- **Pure vacua**: blocking relabels the same quasi-local algebra, and the Hamiltonian is literally the same operator. So
  the ground states and the pure ground states are the same states. Block-aligned intervals have S_block(n) = S_qubit(bn),
  so the log coefficient is unchanged. In the Casimir energy v_block = v/b, which gives the same c. The central charge of
  each pure vacuum is therefore unchanged.
- **Translation**: one-qubit invariance is not lost. T is still a symmetry of the blocked chain, with T^b = block
  translation. It is a fractional shift, a QCA, and not one of the LS hypotheses. Nothing is gained either, since the LS
  class only needs one-block invariance.
  - The vacuum count changes. A period-p qubit vacuum becomes a block vacuum of period p/gcd(p, b).
  - Example: the two Néel vacua (period 2) form one T-orbit of size 2. After blocking they are two block-invariant d=4
    vacua, two orbits of size 1, exchanged by the extra symmetry T.
  - This does not affect c <= d-1, since c is defined per pure vacuum.
- **Consequence**: an unbounded-c family of range-3 qubit chains is an unbounded-c d=4 LS family, which would violate c <= 3.
  The claim is correct. The converse fails: range-3 qubit bonds are a proper subclass of d=4 bonds, so a bound on c for
  range-3 qubit chains says nothing about general d=4 chains.

## C2 free-fermion bound: confirmed, with a counting correction

**Setting.** Each site has Majoranas a_j, b_j. JW-quadratic terms on r consecutive qubits are exactly the Majorana bilinears
with displacement s <= R = r-1; for example X_j Z X_{j+2} = -i b_j a_{j+2}. The Bloch matrix is
h(k) = i sum_{|s|<=R} A_s e^{iks}, a 2x2 Hermitian matrix with h(-k) = -conj h(k).

- z^{2R} det h(z) is a polynomial of degree <= 4R, so it has at most 4R zeros on |z| = 1, counted with multiplicity.
- c = N/4, by the FREE_RANGE.md argument: spectral flow gives N_R = N_L, each Nambu crossing contributes 1/2 to c_R, and the
  k/-k duplication supplies the factor 2.
- An identity part a(k), from a_j a_{j+s} and b_j b_{j+s}, changes nothing: det = a^2 - |b|^2 has the same degree.
- So c <= 2 at range 3, and c <= r-1 at range r.

**Counting pitfall** (my own first script fell into it):
- In number-conserving chains such as TJ, the two Nambu branches ±eps(k) cross zero at the same k. Then det h = -eps^2 has
  double zeros and **never changes sign**, so counting sign changes of det gives 0 crossings for TJ.
- N must count zeros with multiplicity: roots of the Laurent polynomial on the circle, or sign changes of the analytic
  eigenbranches.
- Band touching, a higher-order zero of one branch, is non-conformal and outside c = N/4, as FREE_RANGE.md says.

**Numerics** (`c2_freefermion.py`, output in `c2_freefermion.out`):
- Random chains, maximum zeros found:
  - range 2: 4 (c = 1);
  - range 3: **8 (c = 2)**, reached by 247 of 3000 samples;
  - range 4: 12 (c = 3).
  - Never above 4R. Odd counts (3 of 7500 samples) are tolerance artefacts at near-tangencies.
- TJ chain, H = t1 sum (XX+YY)_{i,i+1} + t2 sum (XZX+YZY)_{i,i+2}, at zero field. I computed interval entropies on the
  infinite chain from the free-fermion correlation matrix, l = 16 to 128, and report 3 dS/dlog l:
  - t2/t1 = 0, 0.5, 0.99: 1.000 (c = 1), 4 zeros;
  - t2/t1 = 1.5, 3, and t1 = 0: 2.00 (c = 2), 8 zeros.
  - At zero field, c = 2 iff |t2| > |t1|. Exactly: with x = cos k, the Fermi-point equation 2t2 x^2 + t1 x - t2 = 0 has both
    roots in (-1, 1) iff |t2| > |t1|. The claim's condition is right.
  - C169 §5.3's "|4J| > 1" is a different statement: it is the condition for four Fermi points at some chemical potential.
- Three random range-3 chains with 8 zeros: entropy slopes 2.00, 2.00 and 2.01 at l = 64 to 128.
- The JW map used for TJ agrees with literal qubit ED (`c3_casimir_jw.py`): on the open L = 12 chain at t2 = 0.5 and 1.5,
  ground energies agree to 1e-8.

## C3 sublattice doubling: confirmed, with corrections on rings

H = sum_i h_{i,i+2}, with h a qubit NN bond and the identity on the middle qubit. One-site translation invariance holds
exactly, since every term is a translate of h_{0,2} ⊗ 1_1. On the ring Z_L, the pairs i ~ i+2 form these graphs:

- **L even**: two cycles of L/2 sites, the even and odd sublattices. So H = H_par(L/2) ⊗ 1 + 1 ⊗ H_par(L/2).
  - The spectrum is all sums of two parent-ring levels; checked to 4e-13 for a random complex bond at L = 8, 10, 12.
  - The ground degeneracy is g_par(L/2)^2.
- **L odd**: ONE cycle 0, 2, 4, ..., L-1, 1, 3, ... of L sites, with every bond (j, j+2) oriented the same way. So H is
  unitarily the parent ring of L sites; checked to 1e-13 at L = 9 and 11.
  - Odd rings are therefore not two copies. They are the **Z2 permutation-twisted sector** of the two copies (cf. REPORT C126).
  - Casimir test with a critical Ising parent (c = 1/2, v_phys = 2v = 4), from exact energies at L = 400 to 1200
    (`c3_casimir_jw.py`, which also checks the formula and the identity against ED): c_eff = 1.000006 on even L and
    **0.250000 = c/2 on odd L**.
  - This matches 2c - 12(h + hbar) with the Z2 twist weight h = hbar = (c/24)(2 - 1/2) = c/16.
  - So c = 2c(h) must be read on even rings, or from entanglement on the infinite chain. Odd rings give c/2.
- **Infinite line and vacua**: the chain is two decoupled infinite parent chains.
  - A parent with m pure vacua gives m^2 degenerate pure vacua, one independent choice per sublattice.
  - T exchanges the sublattices (and shifts), so it permutes these vacua. A product of two identical
    translation-invariant parent vacua is T-invariant.
  - A qubit interval of length l holds l/2 sites of each chain, so S = 2(c/3) log(l/2) + const, with slope 2c.
- **Range r**: h_{i,i+r-1} splits a ring into gcd(r-1, L) cycles of L/gcd sites. When (r-1) | L these are r-1 copies,
  and c = (r-1)c(h).
- **Scope**: at fixed range this is bounded, c <= (r-1) c_max(qubit NN). If the d=2 conjecture (c <= 1) holds, it gives at
  most c = 2 at range 3, the same as TJ. It cannot by itself give growing c at range 3.

## C4 compiler PROOF.md: confirmed; one wrong README sentence

I read PROOF.md line by line.

- **Lemma 1** (occurrences never overlap): correct for the definition used, which forbids any proper prefix of any codeword
  from equalling a proper suffix of any codeword, self-overlap included.
  - Missing hypothesis: on a ring the argument needs **L >= 2l**, so that ring distance decides overlap. For l < L < 2l two
  windows can overlap on both sides.
  - The Theorem with l | L therefore needs N >= 2. At N = 1 the term ĥ_i is not even defined, since its window of 2l qubits
  is longer than the ring.
  - Part (3) (l ∤ L) also needs L >= 2l.
  - This is a minor omission.
- **Lemma 2**: the algebra checks: sum_i (p1_i + p2_i) = sum_i [C_i - C_iC_{i+l} + 1 - l C_i] = P. The identity
  p2_i = 1 - sum_s C_{i+s} uses Lemma 1. The characterization of legal strings is correct, including the argument that
  gcd(l, L) < l when l ∤ L.
- **Lemma 3**: correct. A clean way to see it: ĥ_i = Π_i ĥ_i Π_i with Π_i = C_iC_{i+l}.
  - For any window j that partially overlaps [i, i+2l), C_j Π_i = 0 as diagonal operators by Lemma 1, so C_j ĥ_i = ĥ_i C_j = 0.
  - For j in {i, i+l}, C_j Π_i = Π_i.
  - Hence [C_j, ĥ_i] = 0 for all j.
- **Gap theorem, run decomposition**: correct.
  - The σ-block, the strings whose occurrence pattern is exactly σ, is a tensor product: (⊗_occurrences C^d) ⊗ (outside
    strings with no further occurrence).
  - The reason: a window that partially overlaps an occurrence is never an occurrence, whatever the codeword content, and
    windows inside the outside region do not see that content.
  - So the data part is a sum over runs of H^open_r ⊗ 1. Different runs act on disjoint qubits and commute; this is the
    precise sense of "commuting open parent chains".
  - In an illegal σ no run closes into a cycle: a closed run of l-spaced abutting occurrences covers the ring, so P = 0 and σ
    is legal.
- **Use of h <= 0**: correct.
  - Monotonicity E0(r+1) <= E0(r), subadditivity E0(r) + E0(s) >= E0(r+s), and E_ring(N) <= E_open(N) each need only that the
    added bond has nonpositive expectation, which h <= 0 gives.
  - E0^open(1) = E0^open(0) = 0 and E0^open(N) <= 0 cover the empty and single-occurrence cases.
  - sum r <= floor(L/l) follows from disjointness.
- **K P >= K on illegal blocks**: correct. P depends only on σ, is an integer, and is >= 1 off the legal set. So
  E >= E0^par(N) + K, uniformly in L.
- **Independent numerics** (`c4_compiler_check.py`, my own construction from the PROOF.md definitions, output in
  `c4_compiler_check.out`):
  - Setup: the l = 5 code {00011, 01011} (d = 2) on L = 10, 11, 13, 14, 15, and the l = 6 code {000011, 001011, 010011}
    (d = 3) on L = 12, 13, 15, 17, 18. Bonds: random complex and the swap. K = 0.02 and 1.
  - H is Hermitian. The legal dimension is exactly l d^N when l | L and 0 otherwise. The legal/illegal coupling is exactly 0.
  - The legal spectrum equals l copies of the parent ring spectrum to 5e-14.
  - The lowest illegal level minus (E0^par + K) ranges from +1.1 to +24, so the bound holds and is not tight.
  - For l ∤ L, the global minimum minus (K + E0^open(floor(L/l))) is K times an integer >= 1. Part (3) holds and is
    **saturated** at L = 2l+1: exactly K at L = 11 (l = 5) and L = 13 (l = 6).
- **Code table** (`c4_codes_check.py`, my own exhaustive max-clique search): maximum binary cross-bifix-free code sizes
  for l = 2..9 are 1, 1, 1, 2, 3, 5, 8, 14, which matches PROOF.md. The Lemma 4 family has size F_{l-2} = 1, 2, 3, 5, 8, 13
  for l = 4..9, and its cross-bifix-freeness checks. So d <= 14 at l = 9 needs a searched code (one is listed in the
  output), not Lemma 4.
- **README issues** (not in PROOF.md):
  1. The README says: "So an unbounded-c family on physical qubits at one fixed range exists **if and only if** one exists at
     fixed d <= 8 (or d <= 14 at range 18)."
     - The "only if" direction is unjustified: blocking a range-16 qubit chain gives d = 2^15, not d <= 8.
     - Correct statement: an unbounded-c family exists at some fixed qubit range iff one exists at some fixed d. Blocking
       sends range r to d = 2^(r-1); the compiler sends d to range 2l with F_{l-2} >= d. A family at fixed d <= 8 gives one
       at range 16.
  2. Item 1 says "its spectrum is exactly the parent ring spectrum". This holds up to the additive constant -N λ_max - L K:
     the README form drops PROOF's +K per site and shifts h by λ_max on codeword pairs only. Cosmetic.

## Files

- `c1_c3_checks.py` / `.out`: C1 operator and spectrum identities; C3 even and odd ring spectra.
- `c2_freefermion.py` / `.out`: zero census and entanglement c for range 2 to 4 free-fermion chains and TJ.
- `c3_casimir_jw.py` / `.out`: C3 Casimir readings on even and odd rings; ED check of the JW map.
- `c4_compiler_check.py` / `.out`: literal compiler Hamiltonian; legal sector, gap and part (3).
- `c4_codes_check.py` / `.out`: maximum cross-bifix-free codes for l <= 9; the Lemma 4 family.
