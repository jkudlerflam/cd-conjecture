# Referee report on Cd63a (GPT-6.3-Astra, one run)

Referee: Claude Opus 5.5, independent adversarial read, 2026-12-11. I read TASK.md, RESULT.md, PROOF.md in full, the statement and §§2.1 to 2.3 of `_C201_PROOF.md`, and §§9.90 to 9.92 of `_REPORT_bound_rounds.md`. My own numerics are in `referee/` (script `referee_checks.py`, output `referee_checks_output.txt`, and a smoke rerun of the authors' script in `smoke_check_cd63a.txt`). No other file was modified.

## Verdict

The run claims neither (P) nor (D), and that is the right outcome. I found no mathematical error in the parts I checked line by line. The positive statement, the Petz telescope (22)-(23) and Theorem 2, is correct as written, and its one avoidable weakness is a constant (d^3 can be replaced by d^2). Theorem 1 is correct for the bare commuting-projector bond at d = 1536 with the prescribed ground state, as far as I could check it, and the quantifiers in RESULT.md match what §§4 and 5 prove. The upgrade of Theorem 1 to "every translation-invariant ground state" (§6) is a sketch of a history-state compiler rather than a checkable proof, and the [proved] tag there is generous. Theorems 3 and 4 hold up under the checks I ran. RESULT.md overclaims mildly in two places, both about how much Theorem 2 improves on C201, and in the [proved] tag on the selected construction. None of the results moves C(d) itself: Theorem 2 still has tower thresholds and is vacuous until the number of scales exceeds 2d^3 + 6.

## Findings

### 1. The positive form (20) and the telescope (22), §9. Correct.

I checked every step. The form Q_n is the Wigner-Yanase-Dyson (Lieb) concavity at exponent 1/2 restricted to X tensor identity. The authors' proof through the compressed modular operator V^† Δ V = Δ_{ρ_B} and operator concavity of the square root is valid (I rederived the isometry and the two matrix-element computations). An alternative one-line proof is Lieb concavity plus unitary twirling of C, which I used as a cross-check. The identity δ_n = Q_n(b, D_n) follows because Ω_n(D_n) = Y_n on the support (−ρ_B ≤ Y_n ≤ ρ_B). The square completion (21) is an exact identity with support inverses, the cross term being tr(D_n ⊗ 1)Y_{n+1} = tr D_n Y_n = β_n. Cauchy-Schwarz and telescoping then give Σ_n |δ_n(a,b)| ≤ sqrt(c_1 β_{L-1}) ≤ 1. Nothing uses translation invariance or contiguity of the memory.

For (23), the difference of read and original bond states has vanishing one-site marginals (the channel leaves A untouched and reproduces site 1), so gauge terms drop out and one may use a centred representative with operator norm M. The count Σ_ν |h_ν| ≤ d^2 ||h||_HS ≤ d^3 M is right.

Repairable improvement: use the real operator-Schmidt decomposition of the centred h over Hermitian HS-orthonormal factors. Its coefficients s_k (at most d^2 of them) satisfy Σ s_k ≤ d ||h||_HS ≤ d^2 M, and each factor has operator norm at most one. So (23) and (24) hold with d^2 in place of d^3. I checked Σ s_k ≤ d^2 M numerically on random bonds at d = 2, 3, 4 with the SDP value of M.

Numerics (`referee_checks.py` §C): PSD of Q on contiguous and non-contiguous memories, the Petz exact-marginal property, δ = Q(b, D), the Cauchy-Schwarz bound, the telescoped bound ≤ 1, and (23) with the true M, on translation-averaged random states, ground states and full-rank mixtures at (d, L) = (2,6), (2,7), (3,5). All passed. The observed Σ_n |energy error|/M was far below d^2 in every case.

Scope remark, not an error. The one-site recursion bound d^3 M/(L−2) per site gives only L e_0 − E_L ≤ d^3 M L/(L−2), weaker than cut-and-tile. Its value is entirely through Theorem 2. RESULT.md does not claim otherwise.

### 2. Theorem 2 (§10). Correct. RESULT.md slightly overstates the improvement.

I followed every line.

* §10.1. Monotonicity of c (down) and β (up) under nested memories, from (20) and (21), gives (25) by AM-GM, and the comparison with contiguous memories of lengths b_i, b_{i+1} is valid because [b_i] ⊂ B and B' ⊂ [b_{i+1}] for each endpoint and orientation. The pigeonhole over i sums two telescopes per ν, each at most |h_ν|, so some i has total ≤ 2d^3 M/N. Choosing i uniformly for all ν and both directions is what forces AM-GM instead of Cauchy-Schwarz, and that is handled correctly.
* §10.2. The measurement E_{α,±} = (1 ± G_α)/(2q^2) is a POVM with linear inverse X_{α,±} = ±q^2 G_α, ||X||_1 ≤ q^{5/2}. The martingale identity Σ_j E||r_{vy} − r_v||_HS^2 = E tr r_K^2 − tr r_0^2 ≤ 1 is right, and (26) follows with q^{5/2} sqrt(q) / sqrt(K) ≤ δ from K ≥ q^6/δ^2. This replaces C201's entropy chain rule and does not need the JRSWW recovery theorem, which is a genuine robustness gain.
* §10.3. The marginal correction (D = sqrt(s) T^{-1/2}) is the C201 one, and the bounds ||(1−D) sqrt r||_HS^2 ≤ z and a total change ≤ 2 sqrt z + z are right (checked numerically). The trace-norm chain δ + sqrt(2δ) + δ/2 per join, times M per read bond, gives 3δ + 2 sqrt(2δ). The bond count (L − 2b_i − g − 1) + (2b_i + g − 1) + 2 = L is right, untouched bonds average back to the original because the record is measured only in the discarded gap, and every bond of the rebuilt interior is exact because the corrected buffer marginal is exactly ρ_B.
* F ≤ (2d^3 + 6)/N at δ = N^{-2} holds, and the corollaries E_{2L} − 2E_L ≤ 2MF and L e_0 − E_L ≤ MF follow.

Where RESULT.md overclaims. "The recovery loss changes from inverse square root to inverse first power of the number of scales" is true as a statement about the power of N, but the comparison is not uniform. C201's recovery term is 4 sqrt(2 ln d / n), Cd63a's is 2d^3/N. The new bound is better only once N exceeds roughly d^6/(8 ln d), and it beats the trivial bound 2M only when N > 2d^3 + 6 (23 tower levels at d = 2, against about 6 in C201). The thresholds are also larger (K_i ∝ q^6 δ^{-2} instead of q^2 δ^{-2} ln q), so at a given L the new N is a little smaller, although the heights of the two towers differ by O(1). RESULT.md should say the gain is asymptotic in N, with a worse d-dependence, and could adopt the d^2 constant of Finding 1, which roughly halves the gap.

### 3. Theorem 1, bare version (§§2 to 5, d = 1536, prescribed ground state). Correct as far as I checked.

What I checked by hand.

* §2. Identities (1) and (2), the rank-two overlap bound 2/3, and the helper lemma (3) with η = 1/96, κ = 1/128. For (3) I rederived ρ_{aZ} − (1/3)1 ⊗ ρ_Z = −(1/2)(X^{T_k} − (1/3)1 ⊗ ρ_Z) and the HS norm tr ρ_J^2 − (1/3) tr ρ_Z^2, and the purity bound tr ρ_Z^2 ≤ 1/2 in the second case from the alternating-subspace weight of product vectors. The passage from fidelity to HS distance (2 sqrt x, then projection onto the product form) is right.
* §3. The dimension count 4^3 · 6 · 4 = 1536, that h^0 is a commuting projector with ground energy zero, that each dense and sparse word is annihilated (including reverse words, after the a,b interchange and the sign of D), the flag-word identification (6), and the weight facts d_r ≥ 1/(4L) for 2 ≤ r ≤ L − 1 and ≥ 1/(16R) for narrow and sparse.
* §4. The procedure-1 bound (9). The key step is that for dense r > n the traced flags occupy an interval of length L − n ≥ L + 1 − r, which resolves the word, so the input splits into a mixture in which a_0 b_1 is P_-/3 after tracing c_r, hence a mixture of Schmidt rank two across a_0 | memory. The free mass is at most Σ_{r ≤ n} d_r. The j = L case is handled separately and correctly.
* §5. The procedure-2 bounds (10) to (12). The distinction between third legs in the discarded gap (free, since the other arc may purify a_0 b_1) and third legs beyond the gap in the same arc (charged, since the triple is a pure factor of that arc and so uncorrelated with the other arc and the record) is right and is the crux. The reflected bound on the right bond goes through the reverse words, where the third leg lies inside the rebuilt interval; I rechecked this since the text only says "reflecting". The regime split (m < 2R, max(u,w) ≥ R/4, else (11)) and the constants are right. In the sparse regime the helper list for a right buffer of length w < R/4 is exhaustive given the spacings R − 1, R, 2R of the special positions, and the composite trace-preserving map handles postselection.

Quantifiers. RESULT.md's description of procedure 2 matches the proof: arcs of length L − g with exact marginals, arbitrary quantum correlation between arcs, a shared classical register, channels acting separately on disjoint buffers given the register, exact marginal on all m ≤ L/2 rebuilt sites. It includes the C201 join (record in the gap, fixed correction, rotated Petz with exact reference recovery, u = w = B_i, m ≤ L/2) and the Theorem 2 join. It excludes a quantum side system purifying the gap, m > L/2, u = 0 or w = 0, and any join that controls only interior energies, and the text says so (§8 second check shows the last exclusion is essential). For the bare version the bond h^0 is fixed and L-independent, with E_L = 0 for all L, which is cleaner than RESULT.md's phrasing suggests and is worth stating.

What I did not check. The exhaustive geometry enumeration (I reran the authors' 349504-case check only as a smoke test) and the robustness statement §8 beyond verifying (18).

### 4. Theorem 1, selected version (§§6, 7, every translation-invariant ground state). Plausible, not fully checkable. The [proved] tag is generous.

The logic of §6.4 and §7 is sound given the construction: with ε_L = δ_L/(2L) and positivity of P and Q, the ground space of h_L is the span of the L translated one-marker histories; translation-invariant ground states are mixtures of its momentum states, which §§4 and 5 cover through the origin word; the t → ∞ compactness argument correctly uses closedness of the feasible set of (state, channel) pairs and Carathéodory for the shared register; (17) follows from ||h_L − P|| ≤ L^{-4}; M(h_L) ∈ [1/2 − L^{-4}, 1/2 + L^{-4}]. The directed-row kernel argument of §6.3 (outdegree at most one, sources pinned, cycles killed by t^p V with t > 1, a halting path never feeding a cycle) is correct as an argument.

What is not checkable as written is the finite controller itself (§6.2, §6.3). It is described in prose, N_H, Γ and the quantum work dimensions in (16) are never fixed, and correctness of the transition table (arrival bits, the checking pass, coherent equality tests, register transport) is asserted rather than exhibited. I believe such a controller exists, since nothing in the description requires more than a standard reversible-tape compilation, but "fixed finite d_*" is an existence claim resting on an unwritten program. RESULT.md is candid that d_* is not computed. I would retag the selected version as [proved modulo an explicit compilation] or supply the table.

### 5. "This mechanism cannot give (D)", §6.4. Correct for the specified reward; the RESULT.md heading is broader than the proof.

The computation E_{2L} ≤ 0 (all-l word, activation off, U eigenvectors on the spinors), M ≥ λ/2 from the rotated singlet and triplet tests, and δ_L ≤ sin^2(π/L) from two adjacent markers, are all right, giving L(E_{2L} − 2E_L)/M ≤ 2 sin^2(π/L) for every multiplier. That is a statement about this selector with this reward. The logical point that a channel obstruction is never a lower bound on E_{2L} − 2E_L is trivially true and is already visible from (17). RESULT.md's sentence "This mechanism cannot on its own give (D)" is fine in context, because the next sentence names the reward, but the [proved] tag attaches to the narrower inequality only.

### 6. Theorem 3 (§11, d = 240). Correct as far as checked.

I checked the dimension count 108 + 4 + 128, the divisibility of the region lengths, the three cases and their thresholds (the third-alphabet swap gives z_in ≥ μ/8 when m + 2 ≤ 96, the scale-i block swap gives z_in ≥ μ/4 using (m+2)/F_i ≤ 6/s_i ≤ 3/8, and otherwise a dense distance r ∈ (b, b+g] exists), positivity of the conditioned swap tests on separable inputs, and the final algebra B_out + (17/16)z_in ≥ μ/8, hence (27). The upper-bound half (N = ⌊J/2⌋ Theorem-2 scales fit under L = s_{J+1}) is right in outline; the induction b_i ≤ sqrt(s_{J−N+i}) only needs 47.5 sqrt(s) + O(log N) ≤ s/2 at d = 240, which holds with enormous room. RESULT.md scopes the claim correctly: it is a lower bound on B_out + z_in for a fixed buffer channel acting on a separable input with exact interior, not on B_out alone, and it says the bond-local comparison is left open.

### 7. Theorem 4 (§12, d = 2). Correct.

The selected-triple cost is 1/15 (D_n = (1/2)|0⟩⟨0| on the first memory bit, the 01 to 10 entry of the root −2/sqrt(30)), and 1/(504L) · 1/15 = 1/(7560L). I reproduced 1/15 independently. The complementary-memory identity (28) holds on random pure states at several (d, L, n), which covers memory lengths L/2 ≤ n ≤ L − 2 through reflection. The entrywise root lemma of §12.4 ((sqrt T)_{ij} ≤ T_{ij}/2 for positive contractions with nonpositive off-diagonals) passed 300 random tests, and the sign analysis of T is right: the positive first-third term w/6 at separation j is beaten by the second-third term −2w/6 at r = j + 1. The size condition 2^31 B^6 ≤ L at ν = 128 holds (109 ≤ 128). Note that the theorem needs L ≥ 2^128, and that h = |11⟩⟨11| has zero doubling defect, so this is purely a statement about the ordinary Petz prescription on a chosen ground state, as the text says. I did not check the zero-cost claim of §13 at n = L/2 − 1 beyond confirming (31) (a standard Stinespring/Uhlmann argument) and the sufficiency construction after (32).

### 8. §14 and the infrared remarks. Correct and appropriately modest.

The telescoping L e_0 − E_L ≤ 2C(d)M/(3L) from a doubling constant is right, and RESULT.md correctly says nothing here bounds A/M.

## Does RESULT.md overclaim?

Mildly, in three places.

1. The improvement over C201 (Finding 2). Inverse first power of N is right, but with a d^3 (repairable to d^2) prefactor instead of sqrt(ln d) and larger thresholds, so the gain is asymptotic in N and the bound is vacuous below N = 2d^3 + 6 tower levels.
2. The [proved] tag on the "every ground state" version of Theorem 1 (Finding 4), which rests on a prose description of a finite controller.
3. "This mechanism cannot on its own give (D)" (Finding 5) is proved only for the specified reward. The qualifier is present in the next sentence, so this is a wording issue.

Everything else in RESULT.md matches the proof, including the explicit exclusions (no quantum purification of the gap, exact interior marginal required) and the statement that none of this decides C(d).

## Numerics run by the referee

`referee/referee_checks.py` (python3, numpy, scipy, cvxpy), output in `referee/referee_checks_output.txt`. It tests (1), (2), the rank-two bound, the identity (3) for both helper types, an Uhlmann/SDP evaluation of the best achievable overlap with D given a qubit or alternating-qutrit helper (random inputs plus a Powell search over inputs), the Petz form, identity and telescope (20) to (23) with the SDP value of M, the nested non-contiguous bound (25), the complementary-memory identity (28), the Theorem 4 triple, the entrywise root lemma, the §10.3 correction bounds, the Theorem 2 constant bookkeeping, and the operator-Schmidt d^2 constant. The authors' `check_cd63a.py` was rerun once as a smoke test and passed (`referee/smoke_check_cd63a.txt`).

The referee's numerical script (a Powell search over helper inputs with an SDP at each step) was still running when this report was committed, so `referee_checks_output.txt` may be empty. The numerical statements in the findings above come from the referee's earlier partial runs; the verdict rests on the hand checks.
