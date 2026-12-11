# The "cancelling leakage" loophole for entangled block encodings (agent `loophole`)

Claude Opus 5.5 for Sal Pace, 2026-12-11. Not reviewed by a human; an adversarial agent may attack it.
Part of [qubit_range_shrink_20261211](../README.md). "Range" = number of consecutive qubits a term touches; H is
one-site translation invariant (TI) on the qubit ring; every qubit is counted.

**Bottom line.** No exact compiler below the codeword bound was found. For d=3 the search covered l=2, 3, 4 at
r=4, 5. For l=2 and l=4 the residual stays bounded away from 0, or reaches small values only while ||Q|| diverges;
the single l=3, r=5 run is inconclusive (f = 6.6e-4, still decreasing, V not saved, norms not tracked).
Two exact reformulations come out of this. One of them, Lemma O, is an obstruction that rules out every short-word
(l < l_min) code tested, but the numerics only cover m <= 3, i.e. r <= 5 (l=2), r <= 7 (l=3), and only at local
minima. No gapped analysis was attempted (part (b)) because there is no ungapped
candidate to gap.

## Setting

Code C = span(V), with V: C^d -> (C^2)^l of rank d. The legal sector is V_0 = J_0((C^d)^N), with J_0 = V^{(x)N} on
blocks [kl, (k+1)l) of the ring L = lN. Exactness (ungapped) means: **H J_0 = J_0 (alpha P_N(h) + beta) for every
N >= N0 and for every bond h in a positive-measure set**. As in ../lowerbound, the condition is linear in h, so it
then holds for all complex h. Termwise invariance (H4 of ../encodings) is **not** assumed. Only span(V) matters:
V -> Vg turns h into g h g^{-1}, and that conjugation runs over all bonds.

## Exact statements

* **Lemma T (finite reduction) [proved (sketch); checked numerically; checked by adversary round 3, see
  ../adversary/ATTACK_ROUND3.md].** Let m = max(2, ceil((l-1+r)/l)). The condition holds for
  all N >= m+1 iff there are Q (on r qubits) and B: (C^d)^{m-1} -> (C^2)^{l(m-1)} with
  `sum_{p<l} (Q on qubits [p,p+r) (x) 1) V^{(x)m} - (V(x)V h)(x)V^{(x)m-2} = B(x)V - V(x)B`.
  *Proof.* Write maps (C^d)^N -> (C^2)^{lN} as vectors in E^{(x)N}, with E = C^{2^l} (x) (C^d)^* and e = V in E.
  Then H J_0 - J_0 P_N(h) is the ring sum of translates of a local vector A (x) e^{(x)rest}. A TI ring sum of
  local vectors over a background e vanishes for large N iff A is a telescoping B(x)e - e(x)B. To see this, take a
  basis of E containing e and compare coefficients of strings with a single run of non-e letters. beta is carried by
  the identity part of Q. *Checks* (`feas.py`, `sanity.py`): the trivial l=1 code is feasible at r=2 and not at
  r=1. The thermometer code 0001/1001/1101 (d=3) is feasible at r=6 (residual 3e-14) and not at r=5, which
  reproduces ../lowerbound Thm A/B for that code.
* **Lemma R (r <= l+1, so m = 2) [heuristic; needs proof].** Feasibility holds iff, for **one** Q,
  K = sum_{p<l} (Q at [p,p+r)) - BV^dag(x)1 + 1(x)BV^dag satisfies K (C(x)C) ⊂ C(x)C with logical action exactly
  h + b(x)1 - 1(x)b + const for some b. (A span over independent Q_p is the l-periodic relaxation, feasible by
  blocking, see below; a non-telescoping one-site term changes the ring Hamiltonian.) No proof is written; the
  intended derivation puts B = V b + B_perp and uses (B(x)V) = (BV^dag(x)1)(V(x)V) for isometric V (adversary
  round 3, ../adversary/ATTACK_ROUND3.md, C6). So in this regime the
  loophole is exactly **one-sided invariance** K P = P K P of a two-block term, as opposed to H4's [K,P]=0.
  Theorem B's commutant lemma needs the two-sided version, which is why its proof does not extend.
* **Lemma O (alignment-overlap obstruction, any range) [proved for Hermitian H; checked by adversary round 3, see
  ../adversary/ATTACK_ROUND3.md].** Assume H Hermitian (Lemma T's solver does not assume this). Set G_i(N) = J_0^dag T^i J_0 for 0<i<l, with
  T the one-qubit shift. Exactness gives J_0^dag H = P J_0^dag (H Hermitian), and [H,T]=0, so
  G_i P = J_0^dag T^i H J_0 = J_0^dag H T^i J_0 = P G_i. Hence **[G_i(N), P_N(h)] = 0 for all h**, whatever the
  range. Orthogonal alignments (G_i = 0, Thm A of ../encodings) satisfy this trivially. When d > Lyn(l), G_i != 0
  for some N (Thm A), and the condition becomes a nontrivial constraint that depends only on C. The lemma is
  **vacuous** on codes with orthogonal alignments, which includes every known feasible code: the thermometer code
  has G_1 = G_2 = G_3 = 0 exactly (N=3,4,5, `../adversary/r3_lemmaO.py`), so no nontrivial positive control exists.
  It constrains exactness only at N >= m+1 (Lemma T), and m grows with r.

## Numerics (d = 3)

| l | r | method | result |
|---|---|---|---|
| 2 | 4 | variable-projection gradient on Gr(3,4), 4 seeds | f_min = 0.08357 (all seeds identical) |
| 2 | 5 | same, 2 seeds | f_min = 0.05327 (both identical) |
| 2, 3 | any | Lemma O: random codes, optimised codes | relative commutator 0.14 to 0.28 (N=3,4) |
| 2 | any | minimise the Lemma O commutator over Gr(3,4), BFGS, 6 restarts | smallest of 6 local minima (0.063-0.125, all different); not a floor |
| 3 | any | same over Gr(3,8), 2 restarts (third killed for time) | c_min = 0.16 |
| 3 | 5 | gradient, 1 seed (killed after 10 iterations, unregularised, V not saved) | f = 6.6e-4, still decreasing; see the caveat on norms below |
| 4 | 5 | random codes | 72 of 81 bond directions not achievable (only the 9 trivial one-site/identity ones work) |
| 4 | 5 | gradient, 1 seed, 200 iterations | f 0.53 -> 0.0136, but max ||(Q,B)|| grows to 858; exact rank deficiency stays 72; with Tikhonov weight 1e-6 the same V gives f_lam = 0.029 |
| 4 | 5 | product-state codes (classical words dressed by position-dependent one-qubit unitaries), 80 random word sets with one Haar dressing each | 36 to 44 of 81 directions not achievable; none feasible |

f is the relative squared residual summed over the 81 matrix-unit bonds (0 means exact for all bonds).

**Reading [numerical].** For l = 2 and 3 (d > Lyn(l)) every code tested violates Lemma O at N = 3, 4, so none of
them has an exact compiler with m <= 3, i.e. r <= 5 (l=2), r <= 7 (l=3). Larger ranges need Lemma O at N >= m+1,
not tested (random codes still violate at N = 5, 6, with a relative commutator decaying in N: 0.31, 0.16, 0.095,
0.056 for N = 3..6 at l=2; adversary round 3). The minimisations found local minima only. The decreasing l=3 run was not saved, so Lemma O was not checked on its endpoint.
Because the run is unregularised, it may be the same diverging-norm drift seen at l=4. For l = 4, the only word length
where d=3 can have orthogonal alignments, the residual can be pushed down only along directions where the local terms
blow up. This is approximate compilation with unbounded couplings, like perturbative gadgets, not an exact compiler.
At every point visited the exactly achievable bond space is the trivial 9-dimensional one. **This is not a proof.**
Gr(3,16) is 78-dimensional, and only a few descents were run.

**Negative lesson [proved, trivial].** Relaxing to phase-dependent terms Q_p (an l-periodic H) makes {00,01,10} at l=2
feasible at r=5 (`scan_cls.py 3 2 5`; residual 5e-29). That is just qudit blocking, a 4-level block holding 3 levels.
So one-site TI is essential, and no lower bound for dressed codes can be obtained by that relaxation.

## Precise obstruction picture (c)

* Short words (l < l_min(d)): Lemma O is an h-independent algebraic condition on C, required at every range.
  Numerically it fails for d=3, l=2,3 at N = 3, 4 (so only for r <= 5 / r <= 7, local minima). A proof for all C would need the commutant of {P_N(h)} to be span{T_N^j}
  plus an MPO-rank argument on G_i. That step is **open**.
* l >= l_min: by Lemma R (not yet proved), at r = l+1 the loophole is equivalent to a two-block term that maps C(x)C into itself
  without commuting with its projector. I found no code where this beats the generic deficiency. A proof for all C is
  **open**.
* Gap (b): not reached.

## Reproduce (python3, numpy/scipy, OMP_NUM_THREADS=1)

`feas.py` (solver and literal ring check `ring_check`), `sanity.py` (seconds), `scan_random.py d l r`,
`optimize.py d l r seed iters [--lam=x]` (about 1 to 3 s per iteration at l=4), `overlap.py rand d l seed`,
`overlap_min.py d l restarts` (minutes), `scan_cls.py d l r [indep]`, `lu_dressed.py 3 4 5 1 80` (about 4 min).
Logs are in `logs/`.
