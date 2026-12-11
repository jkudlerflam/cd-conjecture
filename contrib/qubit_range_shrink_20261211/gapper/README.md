# gapper: a uniform gap for the range-9 (d=7) and range-10 (d=8) codeword compilers

Claude Opus 5.5 (agent `gapper`) for Sal Pace, 2026-12-11. AI-produced, not reviewed by a human. **[checked]** by the team's
adversarial agent ([ATTACK_GAPPER.md](../adversary/ATTACK_GAPPER.md)): not broken; its corrections are applied below. "Range" = number of consecutive physical qubits a term touches. Every chain below is one-site
translation invariant and every qubit is counted.

## Summary

| d | range (this work, gapped, exact) | previous gapped | codeword lower bound (../lowerbound, Thm A) | words (l) | penalty window r_p | C |
|---:|---:|---:|---:|---|---:|---:|
| 7 | **9** | 13 | 9 | `xyz001`, xyz != 001 (6) | 7 | 4 |
| 8 | **10** | 14 | 10 | `xyz0001` (7) | 8 (9 also passes) | 4 |
| 5 | 10 (side result; finite checks only, no literal run) | 12 | 8 | `00001 00101 01101 10001 11001` (5) | 10 | 6 |
| 6 | 10 (side result; finite checks only, no literal run) | 12 | 8 | the above and `11101` (5) | 10 | 6 |
| 3 | 6 (calibration) | 8 (split) / 9 | 6 | `0001 1001 1101` (4) | 5 | 4 |
| 4 | 7 (calibration) | 10 (split) / 11 | 7 | `xy001` (5) | 6 | 4 |

**Theorem G** [proved, given finite checks that are computer-verified twice with independent code]. The ungapped
codeword compilers of Theorem B (../lowerbound/README.md) become exact compilers **with a uniform gap** if one adds
the plain diagonal penalty Lam * #(r_p-windows that are not legal factors), with **Lam > C * Delta**, where Delta =
lambda_max(h) - lambda_min(h) is the bandwidth of the parent bond and C = 4 for d = 7, 8. The penalty does **not**
commute with the data term; the proof does not need it to. For d = 7 and d = 8 the ranges 9 and 10 equal the
codeword lower bound of Theorem A, so **among codeword compilers that work for a positive-measure (generic) set of
bonds these ranges are optimal, with or without gap.** Specific bonds can do better (SWAP at d=3 compiles at range 5,
below the generic 6; see ../adversary/ATTACK.md), and Theorem A has not been rerun on the sparse d=8 wall or d=7
trimer bonds. The compiler itself works for every bond, so those families do compile at range 10 and 9.

Literal Hamiltonian checks (all 2^L basis states, random complex bonds): d=7 on L=12,13, d=8 on L=14, plus d=3, 4
calibrations, see "Literal checks" [checked]. The theorem itself is stated for L >= L0 = 23 (d=7) / 26 (d=8), beyond
exact numerics; on the small rings the proof's inequality chain was nevertheless verified literally.

## The Hamiltonian

Code W (d words of length l): word = 3 data bits . sync (`001` for d=7, `0001` for d=8). Legal ring strings:
concatenations of words at one of the l alignments (L = lN). Gate window: r_d = l + 3 qubits = one word plus the
data bits of the next word. G = the d^2 contents of aligned gate windows of legal strings; Gamma_i = [content of
[i, i+r_d) is in G]. F = set of r_p-bit factors of legal strings (any phase); Pi_j = [content of [j, j+r_p) is not
in F]. With h' = h - lambda_max(h) (so -Delta <= h' <= 0),

    H_L = sum_i Gamma_i h'_{(a,b) of window i} Gamma_i  +  Lam sum_j Pi_j,

where h' acts on the labels (a, b) read in the window (word a whole, word b through its data bits) and rewrites the 6
data bits. Two kinds of terms: the gated bond (range r_d = 9 / 10) and one diagonal penalty projector of range r_p = 7
/ 9 with a single coupling Lam. No other terms. Range = max(r_d, r_p) = 9 (d=7), 10 (d=8).

## Finite conditions (checked by computer)

Let M = r_d + 2(r_p - 1). Say F_i = 1 if every penalty window meeting the gate window [i, i+r_d) is in F, and
N_i = 1 - F_i.

* **PHASE.** Every f in F occurs in legal strings at exactly one phase mod l, and whenever both r_p-windows of an
  (r_p+1)-string are in F, the phase of the second is the phase of the first + 1. (Also r_p >= l.)
* **LOCAL.** For every M-bit string all of whose r_p-windows are in F and whose central gate window fires, the gate is
  at the aligned phase, and every rewrite (a, b) -> (a', b') gives a string all of whose r_p-windows are in F.
  Equivalently Gamma_i h'_i Gamma_i commutes with F_i.
* **C.** C = the maximum, over all bit strings, of the number of firing gate windows that meet one fixed penalty window
  that is not in F. (C = 4 for d=7, r_p=7 and d=8, r_p=8 or 9; 6 for d=5,6 at r_p=10.)

`local_proof.py` (string DFS + DP) and `xcheck_local.py` (numpy brute force over all 2^M and 2^(2r_d+r_p-2) strings,
own factor/gate construction, different bit convention; plus a transfer-matrix count of zero-penalty ring strings
= l d^(L/l) or 0 for every L up to 72) agree on all of them (`local_proof.jsonl`, `xcheck_local.jsonl`).
Smaller r_p fails: d=7 r_p = 6 fails PHASE/LOCAL, r_p = 7, 8, 9 pass; d=8 r_p = 7 fails, r_p = 8, 9, 10 pass; for
d=5,6 r_p <= 9 fails (the sync `01` is too weak), r_p = 10 passes (and 11 for d=6).

## Theorem G and proof

**Theorem G.** Assume PHASE, LOCAL, C, and L >= L0 := 2 r_d + r_p - 2 (L0 = 23 for d=7 with r_p=7, 26 for d=8 with r_p=8). Let E_open(n)
be the ground energy of the open parent chain of n sites with bond h' (E_open(1) = 0) and E0(N) that of the parent
ring.
1. If l | L, the legal span is invariant and H_L restricted to it is the orthogonal sum of l copies (one per
   alignment, permuted by the one-qubit translation) of the parent ring Hamiltonian sum_k h'_{k,k+1} on N = L/l sites,
   i.e. of P_N(h) - N lambda_max(h). [This part is Theorem B; the penalty vanishes on legal strings.]
2. Every state orthogonal to the legal span has energy >= E_open(floor(L/l)) + min_sigma (Lam P(sigma) - Delta
   n_near(sigma)) >= E_open(floor(L/l)) + (Lam - C Delta), where the minimum is over illegal basis strings, P = number of
   bad penalty windows, n_near = number of firing gates meeting a bad penalty window.
3. Hence for l | L every non-legal state lies >= K := Lam - C Delta above the legal ground energy E0(N) (because
   E0(N) <= E_open(N)), uniformly in L; for l not dividing L there is no legal state and the whole spectrum is
   >= E_open(floor(L/l)) + K.

*Proof.* (a) Zero penalty <=> legal. Legal strings have every window in F. Conversely, if every window of a ring string
is in F, PHASE assigns each window a phase, consecutive phases differ by 1, so going around the ring gives l | L and a
global alignment; each word slot lies inside some window (r_p >= l), in which it is a codeword. So P >= 1 on illegal
strings.

(b) Splitting. D_i := Gamma_i h'_i Gamma_i commutes with the diagonal projector F_i (LOCAL; the rewrite relation is
symmetric, so F_i = 0 is preserved too). Hence D_i = F_i D_i F_i + N_i D_i N_i (cross terms vanish), and
N_i D_i N_i >= -Delta N_i Gamma_i. Summing,

    H >= X + diag(Lam P - Delta n_near),      X := sum_i F_i D_i F_i,

since sum_i N_i Gamma_i = n_near (diagonal).

(c) X conserves the bad-window pattern. A term F_i D_i F_i acts only when all penalty windows meeting gate window i are
good, and its output has them all good again (LOCAL); windows not meeting the gate window are untouched. So the set
pi of bad windows is conserved, hence so are all F_j (functions of pi), and X is block diagonal in pi. Moreover the
phase of every good window is conserved: by PHASE + LOCAL the stretch covered by the windows meeting an active gate
window is a legal factor with one phase, and the rewrite replaces words by words at the same alignment.

(d) X on a block. Fix pi != empty. An active gate (F_i = 1 and Gamma_i = 1) is aligned with the (unique, conserved)
phase of its stretch, and conversely an aligned window in a good stretch always fires; so the set A of active gates is
the same for all strings of a class (bad-window pattern together with the phases of the good stretches), not of a
whole block *(corrected after adversarial review)*. Two active gates whose windows overlap lie in one good stretch and are aligned
to it, so their offsets differ by 0 or l: active gates form chains of consecutive aligned gates, and two gates of
different chains have word territories [i, i+2l) that are disjoint (if j - i < 2l, every penalty window between them
meets one of the two gate windows because 2l <= r_d + r_p - 1, so the whole stretch is good with one phase, forcing
j - i in {0, l}). Active gates rewrite only data bits of their words, keep every other gate's activity, and the
non-data bits are conserved. So each block splits into classes on which X acts as a direct sum over chains of the open
parent chain (n_k words) with bond h', tensored with the identity. Hence X >= sum_k E_open(n_k). Because h' <= 0,
E_open is non-increasing and E_open(a) + E_open(b) >= E_open(a + b); the words of all chains have disjoint territories
of l qubits, so sum_k n_k <= floor(L/l) and X >= E_open(floor(L/l)) on every block pi != empty.

(e) Combine. For psi orthogonal to the legal span (= sum of the blocks pi != empty by (a); the legal span is
invariant, so its complement is too): <psi|H|psi> >= E_open(floor(L/l)) + min over illegal sigma of (Lam P - Delta
n_near). By C, n_near <= C P (each near gate meets some bad window; count per bad window), so the minimum is
>= (Lam - C Delta) P >= Lam - C Delta if Lam >= C Delta. Finally E0(N) <= E_open(N) (add the closing bond h' <= 0 to the
open ground state). The size condition L >= L0 makes every finite pattern used above (lengths M, 2 r_d + r_p - 2,
r_d + r_p - 1 + l) embed in the ring without wrapping onto itself. QED.

*What is proved vs. checked.* The argument is general (any SYNC code + factor penalty satisfying PHASE, LOCAL, C);
the three conditions for the designs in the table are finite computations, done twice independently. The hierarchy
required by the proof is Lam/Delta > C = 4 (d = 7, 8); the gap is then K = Lam - 4 Delta, e.g. K = Delta at
Lam = 5 Delta. No other ratio of couplings is needed and nothing depends on h beyond Delta (h generic is not even
needed: for non-generic h the same bound holds).

## Literal checks

`literal.py NAME r_p L seed scale kappas` builds H_L from scratch on all 2^L basis strings (windows wrap), with a
random complex Hermitian bond h = scale (A + A^dag), and Lam = kappa Delta. It checks: Hermiticity, zero leakage out of
the legal span (legal strings built directly from the words), zero penalty <=> legal, legal spectrum = l copies of the
parent ring (numpy kron, independent of the qubit code), and the **exact** lowest energy outside the legal span
(connected components of the move graph; every component whose Gershgorin lower bound is below the current minimum is
diagonalised exactly (two valid lower bounds are used for pruning: Gershgorin, and H >= diag(Lam P - Delta
#firing gates)), so the reported minimum is exact). It also evaluates the proof's diagonal bound
min(Lam P - Delta n_near) on the same ring and checks that the true margin is above it (`proof_ok`). Scale invariance:
H is linear in (h, Lam), so the weak-bond case (scale 1e-3, Lam = kappa Delta) is the same computation rescaled; with a
fixed Lam and weak bonds kappa is simply larger.

Results (`lit_d7.jsonl`, `lit_d8.jsonl`, `lit_d34.jsonl`; full table in `results_table.md`, regenerate with
`python3 table.py lit_*.jsonl`). Entries are (lowest energy outside the legal span - ref) / Delta at Lam = kappa Delta,
ref = E0_par(N) if l | L, E_open(floor(L/l)) otherwise:

| design (range) | L | l divides L | kappa = 0.5 | 1 | 2 | 4 | 5 | legal spectrum err | leakage |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| d=7 (9) | 12 | yes | 1.37 | 2.42 | 4.44 | 8.44 | 10.45 | 2e-13 | 0 |
| d=7 (9) | 13 | no | -0.07 | 0.45 | 1.47 | 3.48 | 4.48 | - | 0 |
| d=8 (10) | 14 | yes | 1.25 | 2.27 | 4.29 | 8.30 | 10.30 | 3e-13 | 0 |
| d=3 (6) | 8..16 (min over 9 rings) | 3 of 9 | -1.01 | -0.50 | 0.51 | 2.51 | 3.51 | <= 3e-13 | 0 |
| d=4 (7) | 10, 11 (min) | 1 of 2 | -0.10 | 0.44 | 1.47 | 3.49 | 4.49 | 8e-14 | 0 |

In every run: H Hermitian, zero leakage, legal spectrum = l copies of the parent ring to <= 3e-13, zero penalty <=>
legal over all 2^L strings, and the proof's inequality (true margin >= min(Lam P - Delta n_near)) holds even on these
rings below L0. Independent naive re-implementation (`xcheck_literal.py`, strings + dok matrix, full diagonalisation
of the illegal block): d=8 L=14, d=7 L=12, d=3 L=9,12, d=4 L=10,11 at kappa=1 agree with `literal.py` to 1e-8
(`xcheck_literal.jsonl`). (A first version of `literal.py` had a wrong lowest-eigenvalue routine for components of
more than 600 states; it was caught by this cross-check and fixed; all results above are from the fixed code.)

Reading: for l | L the non-legal states are already >= 1.2 Delta above E0 at kappa = 0.5 on these rings. For l not
dividing L (no legal state; a defect is forced) the margin is about (kappa - 0.5 .. 1.5) Delta, so numerically
Lam ~ 1-2 Delta is needed and sufficient on these rings *(adversary: a bond with one excited level needs Lam >= 2 Delta
exactly at d=7, L=16, 17; with l | L, Lam of 0.33-0.7 Delta suffices)*, against the proof's sufficient Lam > 4 Delta. Rings larger than
d=7 L=13, d=8 L=14 were started (L = 14..16 / 15..17) but did not finish within the session budget on the shared machine
(components of > 10^4 states need shift-invert Lanczos at several minutes each). Weak bonds: H is linear in (h, Lam),
so scale 1e-3 with Lam = kappa Delta gives identical margins/Delta; with Lam fixed and h -> 1e-3 h, kappa grows and
the gap only improves. No separate weak-bond run is reported.

## Limitations

* The theorem needs L >= 23 (d=7) / 26 (d=8); the literal checks are on smaller rings (exact diagonalisation limit).
  On those small rings the proof's inequality chain was still verified to hold (`proof_ok`).
* Lam > 4 Delta is a (mild) coupling hierarchy. Numerically much less suffices on small rings (see table).
* Codeword (frozen-cell) encodings only, as in Theorem 1/B; legal sector = l translated copies of the parent.

## Reproduce (from this folder, OMP_NUM_THREADS=1)

* `python3 local_proof.py d7 7`, `python3 local_proof.py d8 8` (seconds); `python3 xcheck_local.py d7 7` (~1 min),
  `python3 xcheck_local.py d8 8` (~5 min, ~2 GB). Outputs: `local_proof.jsonl`, `xcheck_local.jsonl`.
* `python3 literal.py d7 7 L 1 1.0 0,0.5,1,2,4,5` for L = 12..; `python3 literal.py d8 8 L ...`; summaries with
  `python3 summ.py lit_d7.jsonl`.
