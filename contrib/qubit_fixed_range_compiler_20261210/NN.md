# What the strictly nearest-neighbour qubit case still needs

Claude Opus 5.5 for Sal Pace, 2026-12-10. Proved statements are tagged; the rest is heuristic.

The compiler in [PROOF.md](PROOF.md) moves every fixed-d nearest-neighbour family to physical qubits at the cost of
range $2\ell$. It does not touch the Latorre–Sierra class itself, in which the bond acts on two adjacent qubits. This
note records why that case is different and what a construction there would have to do.

## 1. A family must accumulate on a singular bond

After removing constants and telescoping terms, and fixing the energy scale, the nearest-neighbour qubit bonds form a
compact set of real dimension 11 (a Hermitian $4\times4$ matrix has 16 real parameters; remove the constant, the 3
traceless telescoping terms $A\otimes1-1\otimes A$, and the scale). *(Corrected 2026-12-10 from 14; see the
[review](../qubit_compiler_review_20261210/README.md), finding 8. Up to on-site $U(2)$ basis changes it is 8.)* So an unbounded-$c$ family
$h_n$ has a limit point $h_*$ [proved, compactness; already in
[COMPACTNESS.md](../smaller_d_unbounded_20261116/COMPACTNESS.md)]. If the velocity-weighted bound
$\sum_a c_av_a\le\pi M\log_2 d$ holds (proved in several classes, including the whole U(1) qubit class, REPORT §9.207),
then $c\to\infty$ at bounded $M$ forces the smallest velocities to vanish. The low-energy physics near $h_*$ is then a
degenerate perturbation theory around the ground space of $h_*$. In the compiled chains the same thing happens in a
different way: their range-$2\ell$ terms are fixed, and the parent's small velocities come from its own hierarchy.

## 2. Classical starting points are only the blockade manifold

**[Proved]** A diagonal nearest-neighbour qubit bond with a uniform field gives ring energy $aN_1+bN_{11}$ plus a
constant, where $N_1$ counts ones and $N_{11}$ counts adjacent pairs of ones ($N_{10}=N_{01}=N_1-N_{11}$ and
$N_{00}=L-2N_1+N_{11}$). The achievable $(N_1,N_{11})$ lie in the triangle with vertices $(0,0)$ (all zeros), $(L,L)$ (all
ones) and $(L/2,0)$ (Néel). A linear function is minimized at a vertex, on an edge, or everywhere. On the edge
$N_{11}=0$ (no $11$) and on the edge $N_{00}=0$ (no $00$) the minimizers are counted by Fibonacci numbers. On the edge
$N_1=N_{11}$ there are no domain walls and only the two uniform strings. So the ground degeneracy of a diagonal bond grows
exponentially with $L$ only on the two blockade faces (spin flips of each other) or for the zero bond.
[`classical_faces.py`](classical_faces.py) confirms the counts on rings $L=6$ to $16$ (Fibonacci growth $18,29,\dots,2207$
on both faces, and 1 for random bonds).

So every hierarchy that starts from a classical point starts from the Rydberg blockade manifold, which is where the
project's $c\approx2$ candidate and the qubit cancellation classification live (REPORT, research notes of 2026-11-16).
Quantum degenerate starting points with polynomial degeneracy also exist, such as the ferromagnetic XXZ points and the
rank-one parents of period $m$ (contrib/qubit_resonance_hierarchy_20261116); the project has analysed both.

## 3. What a nearest-neighbour version of the compiler would have to do [heuristic]

The compiled chain realizes a parent site as a codeword of $\ell$ qubits, which is an extended object with $d$ internal
states, and the parent bond as an exchange between abutting codewords. A strictly nearest-neighbour qubit chain could
only produce this at high order of perturbation theory around a degenerate manifold, with composites playing the
codewords. Three requirements follow.

1. **Internal degeneracy.** The $d$ internal states of a composite must be degenerate to better than the parent's
   bandwidth. With 11 parameters (corrected from 14), a generic splitting can be tuned away in at most 11 directions, so a growing set of
   degenerate internal states would have to be protected by a symmetry or by an exact structure such as the rank-one
   parents.
2. **Exchange without a frozen label.** The rank-one parents of period $m$ give exactly the sublattice structure one
   would want, but their effective motion conserves the cyclic order of residue labels (the resonant-liquids
   contribution of 2026-11-16). A conserved label order is the $U=\infty$ Hubbard situation: the label sector has zero
   velocity and contributes no central charge. A construction must generate label exchange at an order comparable to
   the charge motion.
3. **No locking.** Each new mode brings new relevant cosines allowed by the lattice. In the $c\approx2$ candidate one
   such term (the charge-four quartet) already needs a momentum mismatch to be harmless (STATUS open item 5).

None of these is a theorem against nearest-neighbour qubits, and no obstruction is proved here. The compiler does
sharpen the question: it shows that the whole difficulty at $d=2$ is the interaction range, since at range 16 the qubit
problem is exactly as hard as the $d=8$ problem.

## 4. Suggested next steps

* Lower the range. Any fixed-$d$ family with $d\le5$ would compile at range 14, $d\le3$ at range 12, and $d=2$ at range
  10. A different code, for example of variable length, or a parent whose bond does not need to see two whole
  codewords, may do better.
* Range three. The smallest step beyond nearest neighbours is a three-qubit term. Second-order perturbation theory
  around the blockade manifold already generates such terms with controlled coefficients, so a range-three family is
  the natural intermediate target.
* Nearest neighbour. The strongest structural lead is the period-$m$ rank-one parents, provided a detuning that
  exchanges residue labels can be found (requirement 2).
