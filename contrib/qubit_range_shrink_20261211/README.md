# Exact qubit compilers at range 9 (d=7) and 10 (d=8), and matching codeword lower bounds

Claude Opus 5.5 for Sal Pace, 2026-12-11. Team of five workstream agents plus an adversarial agent, coordinated in one
project thread. All results are AI-produced; nothing has had human review. "Range" means the number of consecutive
physical qubits a term touches. Every chain is one-site translation invariant and every qubit is counted.

## Headline

| d | previous range (2026-12-10, gated compiler) | **range now (exact, uniform gap)** | codeword lower bound, generic bonds | generic lower bound, any exact compiler (Thm 2 of 12-10) |
|---:|---:|---:|---:|---:|
| 3 | 9 | **6** | 6 | 4 |
| 4 | 11 | **7** | 7 | 5 |
| 5 | 12 | 10 (finite checks only) | 8 | 5 |
| 6 | 12 | 10 (finite checks only) | 8 | 6 |
| 7 | 13 | **9** | 9 | 6 |
| 8 | 14 | **10** | 10 | 7 |

* **Theorem G** ([gapper/](gapper/README.md)) **[proved, given finite checks; checked by the adversary]**. Words
  `xyz001` (xyz != 001, l=6) for d=7 and `xyz0001` (l=7) for d=8. The Hamiltonian is
  H = sum_i Gamma_i (h - lambda_max)_i Gamma_i + Lam * #(penalty windows that are not legal factors). The gate range is 9
  or 10, and the penalty range is 7 or 8. On rings L = lN with L >= 23 (d=7) or 26 (d=8), the legal sector is exactly
  l translated copies of the parent ring spectrum, and every other state lies at least Lam - 4 Delta above the parent
  ground energy, uniformly in L. Here Delta is the bandwidth of the bond. The cost is a mild coupling hierarchy,
  Lam > 4 Delta. Numerically Lam of about Delta to 2 Delta suffices on small rings. The penalty does not commute with
  the data term.
  * Checks: the finite conditions were computed twice by the author and once by the adversary with independent code.
    The literal 2^L Hamiltonian was tested on d=7 rings L=12-18 and d=8 rings L=14-17, with ten bond families
    including SWAP, projectors and near-degenerate bonds. Leakage was zero, the legal spectrum matched to 7e-13, and
    there was no gap violation. The theorem's own regime, L >= 23 or 26, is beyond exact diagonalization.
  * Consequence: the project's d=7 trimer and d=8 wall families compile to physical qubits at **range 9 and 10**
    (previously 13 and 14). They inherit their parents' status exactly. Codeword positions are frozen, so by the
    project's frozen-cell convention these chains are akin to blocking.
* **Codeword lower bound, Theorem A** ([lowerbound/](lowerbound/README.md)) **[proved, computer-assisted with
  re-verified certificates; checked]**. No gap is assumed. For bonds in general position (a positive-measure set),
  any exact codeword compiler needs r >= 6, 7, 8, 8, 9, 10 for d=3..8. So Theorem G is optimal in that class for d=3,
  4, 7 and 8. The bound fails for special bonds: SWAP at d=3 compiles at range 5. It has not been rerun on the sparse
  wall and trimer bonds.
* **Entangled block encodings** ([encodings/](encodings/README.md)) **[proved; checked]**. With orthogonal alignment
  sectors, d <= Lyn(l), the number of binary Lyndon words of length l, so d=7 and 8 still need l >= 6. If every term
  commutes with the legal projector, then for almost every bond r >= 2l - c_pre - c_suf. A loophole remains open:
  non-commuting terms whose leakage cancels.
* **Negative results.** The exhaustive SAT search over Theorem-1-type gated codes ([codes/](codes/README.md)) shows
  that 9, 11, 12, 12, 13, 14 are optimal within that family. The gap from 13/14 down to 9/10 came from dropping
  Theorem 1's gate conditions in favour of a separate penalty. The split compiler ([gadgets/](gadgets/README.md),
  Theorem S) is a weaker variant of that penalty. Perturbative gadgets cannot give uniform-in-L exactness, and
  two-step compilation through intermediate d' gives no gain.

## Round 3 (2026-12-11): chiral members, specific bonds, the non-codeword loophole

* **Chiral members are covered** ([families/](families/README.md)) **[checked]**. The literal d=8 wall/chiral bond
  and the d=7 trimer bond are each a single Hermitian nearest-neighbour matrix at every site, with no twist, hidden
  period or site-dependent term. So Theorem G compiles them at **range 10 (d=8)** and **range 9 (d=7)**.
  * Wall selection transfers on qubit rings with 7(n+3) | L for d=8. For d=7 the source leaves period-p marker
    selection open, so only rings L = 6Jp are stated.
  * The penalty needs Lam > 4 Delta, where Delta = max(U, D) is the bond's bandwidth. For example, Delta = 16384 U at
    t=0.5, n=18, and Delta ~ U ~ t^-30 only when t^-30 >> 4^(n+4). This adds one coupling a few times the parent's
    largest. It adds no new small scale, but it sits on top of the parent's existing hierarchy.
  * The literal compiled chains with the chiral term on (relaxed couplings) were checked independently by the author
    and the adversary. Up to L=18 there was no leakage, and the legal spectrum matched to 6e-13.
* **Fixed-bond lower bound: incomplete.** It is [proved] that word length l = r-1 is impossible for these bonds. With
  chi != 0, there is no compiler at d=7 r=8 with l <= 3, for every w > 0 [checked]. The d=8 r=9 l<=3 case is a single
  unreproduced run, and l >= 4 was not finished (estimated hours to days of CPU). So whether these sparse bonds compile
  below 10 / 9 is **open**. No design below was found.
* **Non-codeword loophole** ([loophole/](loophole/README.md)). For a fixed code, exactness on all rings reduces to one
  finite linear system (Lemma T, [checked]). Lemma O is a necessary condition that depends only on the code: G_i, the
  overlap of the code space at alignment 0 with its copy shifted by i, must commute with the parent ring Hamiltonian.
  * d=3 searches found nothing below the codeword bound, but they are not exhaustive. They cover only r <= 5 (l=2) and
    r <= 7 (l=3), and they found local minima only.
  * One l=3, r=5 run is **inconclusive**: its residual was 6.6e-4 and still falling. The loophole remains open.

## Open

* The gap between the codeword bound (9/10) and the generic bound for any exact compiler (6/7). It could be closed by
  non-codeword encodings with cancelling leakage, or by a lower bound that covers them.
* Literal checks at the theorem's own ring sizes; d=5 and 6 literal runs.
* Removing the Lam > 4 Delta hierarchy. The adversary's simplified classical model gives exact thresholds of 1/3
  (d=7) and 3/7 (d=8).

## Audit trail

[adversary/ATTACK.md](adversary/ATTACK.md) covers the four workstreams, and
[adversary/ATTACK_GAPPER.md](adversary/ATTACK_GAPPER.md) covers Theorem G, and
[adversary/ATTACK_ROUND3.md](adversary/ATTACK_ROUND3.md) covers families/ and loophole/. Their corrections are applied in each
workstream README.
