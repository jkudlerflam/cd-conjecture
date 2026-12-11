# qubit/ — compiled d = 8 check and small-range qubit candidates

Claude Opus 5.5 (qubit member of the c_numerics team) for Sal Pace, 2026-12-11. **Status: complete for this session;
the adversarial pass of the team is pending.** No human review. All numbers come from scripts in this folder.
"Range" is the number of consecutive physical qubits a term touches. All c values are the Virasoro central charge
per pure vacuum.

## Summary

| Item | Outcome |
|---|---|
| A. Compiled qubit chain of the literal eight-state bond (l = 8, range 16) | **[numerical, exact to 1e-12]** Every prediction of the compiler theorem holds on rings L = 16, 24 (whole 2^L space) and L = 32 (legal-pattern subspace), and on incompatible rings L = 17, 18, 20, 23. |
| B(i). Range-10 wall-spacing chain, λ = 0 | c = 1 exactly by reduction to the SU(2) chain; open-chain DMRG reads RESULT_I0 |
| B(i). Range-10 wall-spacing chain, λ = J | c = 2 exactly by reduction to the SU(3) chain; open-chain DMRG reads RESULT_I1 |
| B(i). Family p → c = p − 2 | Exists (range 2p + 2), checked exactly for p = 3..7; **at fixed range c saturates** (range ≤ 10 means p ≤ 4, c ≤ 2). |
| B(ii). δ = 1/8, h = 1.755, the slopes 3.06 / 2.60 | RESULT_II |
| B(iii). δ = 3/16, h = 1.783 | RESULT_III |

## A. Compiled qubit version of the eight-state family

**Parent.** The literal 64 × 64 bond of [d8_wall_band_20261204/bond.py](../../d8_wall_band_20261204/bond.py),
`full_bond(w=1/8, D=16, g=t, lam=t**5, U=20, a=4)` with t = 1/2 (field = termination = wall_mu = 0). These are
relaxed controls, far from the theorem's g = t, λ = t⁵, U = t⁻³⁰, D = 4096; the check concerns the compiler, which
holds for any Hermitian bond. λ_max(h) = 20.0625.

**Code and qubit chain.** The Fibonacci cross-bifix-free code of length l = 8 (words 0 x 0 11 with x ∈ {0,1}⁴ free of
11; PROOF.md Lemma 4): 00000011, 00001011, 00010011, 00100011, 00101011, 01000011, 01001011, 01010011. The qubit ring
is H = Σ_i [K − (l−1)K C_i + C_i C_{i+l}(ĥ_i − λ_max − K)], range 16, built literally on bit strings (codeword
detection at every window position).

**Method.** Every off-diagonal element joins two strings with an abutting codeword pair at the same i, so the set S
of such strings is closed and every other basis string is an exact eigenstate with its diagonal energy. S splits into
occurrence-pattern blocks (PROOF.md Lemma 3), each diagonalized densely: this gives the **complete** spectrum of the
whole 2^L space for L ≤ 24 (at L = 24: 16.8 M strings, |S| = 385 024 in 293 312 blocks). At L = 32 the 32 768 legal
strings (8 alignments × 8⁴) are acted on by the literal operator; no amplitude leaves the subspace.

| Ring | K | Levels below E₀ + K | 8 × parent | max deviation | lowest non-legal level | predicted floor (l+1)K + E₀ᵒᵖᵉⁿ(N−1) |
|---|---|---:|---:|---:|---:|---:|
| L = 16 (N = 2), full space | 1 | 72 | 72 | 4e−14 | 9.0 | 9.0 |
| L = 16, full space | 1/4 | 72 | 72 | 4e−14 | 2.25 | 2.25 |
| L = 24 (N = 3), full space | 1 | 216 | 216 | 2e−13 | −11.0831 | −11.0831 |
| L = 32 (N = 4), legal subspace | 1 | 648 | 648 | 8e−13 (whole legal spectrum vs 8 × parent) | — | — |
| L = 32, legal subspace | 1/4 | 640 | 640 | 8e−13 | — | — |

Parent ground energies (bond shifted by −λ_max): −40.125, −60.1875, −80.25 for N = 2, 3, 4 (ED, N = 4 has 4096
states). The non-legal floor is attained exactly, so the sharp floor of the review is tight here.

**Incompatible rings** (l ∤ L, L = 8N + r): ground energy (r+1)K + E₀ᵒᵖᵉⁿ(N) and degeneracy L·2^r·g_open, as predicted.

| L | r | K = 1: E₀ (= prediction) | degeneracy (= L 2^r g_open, g_open = 1) | K = 1/4: E₀ (= prediction) |
|---|---:|---:|---:|---:|
| 17 | 1 | −18.0831 | 34 | −19.5831 |
| 18 | 2 | −17.0831 | 72 | −19.3331 |
| 20 | 4 | −15.0831 | 320 | −18.8331 |
| 23 | 7 | −12.0831 | 2944 | (not run) |

**What this does and does not say.** That c(compiled) = c(parent) per pure vacuum is a **theorem**
([PROOF.md](../../qubit_fixed_range_compiler_20261210/PROOF.md), [review](../../qubit_compiler_review_20261210/README.md));
these numbers only confirm the implementation on the literal eight-state bond. Direct qubit DMRG of the compiled chain
would add nothing: its low sector is exactly l copies of the parent, the codeword positions are frozen, and range-16
projector terms make an MPO and its convergence much harder than DMRG on the parent (compare B(i), where even range-10
word terms stall two-site DMRG). The open question for this family stays the parent's interacting c.

## B. Small-range qubit chains with c > 1 claimed or suggested (range ≤ 10)

SURVEY_TABLE

### B(i). The range-10 wall-spacing chain

WALL_SECTION

### B(ii). δ = 1/8, h = 1.755: are the open-chain slopes 3.06 and 2.60 converged?

II_SECTION

### B(iii). δ = 3/16, h = 1.783: independent iDMRG

III_SECTION

## Reproduction

All scripts run with numpy, scipy and physics-tenpy 1.1.1, one thread (`OMP_NUM_THREADS=1` etc.), from this folder.

| Script | What | Runtime (loaded 4-core box) |
|---|---|---|
| `compiled_d8_check.py` | Task A, writes `compiled_d8_check.json` | ~10 min, 3 GB |
| `wall_ed.py` | open-chain sector selection and the p = 3..7 family reduction, writes `wall_ed.json` | 1 min |
| `wall_dmrg.py` (`run_wall_queue.sh`) | logical SU(q) and qubit DMRG, outputs in `wall_out/` | ~1 h |
| `fourterm.py` (`run_fourterm_queue.sh`, `run_finite_queue.sh`) | iDMRG, controls, open chains; `python3 fourterm.py check` verifies the real frame against dense ED of the Pauli Hamiltonian | ~1.5 h |
| `fit_c.py` | all c fits, writes `fits.json` | seconds |
