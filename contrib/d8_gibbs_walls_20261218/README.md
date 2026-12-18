# Thermal selection of the eight-state wall pattern

**[Proved]** for the original and positive reweighted endpoint pins.
The low-temperature pressure, and the finite-aspect-ratio trace after
allowing for the translation multiplicity, transfer from one selected
sector to the full physical ring. This closes the wall-entropy question
in the [Lemma E discussion](../d8_lemmaE_20261211/README.md).
It does not assume that the selected sector is critical.

## Hypotheses and bounds

Use the one-site translation-invariant Hermitian nearest-neighbour
$d=8$ chain with unit termination and **either** scalar selector under
the hypotheses of [the wall theorem](../d8_uniform_walls_20261207/README.md).
In particular $M=n+2$ with $n\ge1$, $b=M+1$, $a=4$, $0<w\le1$,
$D\ge1$ satisfying the scalar test, $B=B_M>0$, $\kappa=5B$,
$\nu=2F(M,M)-b\kappa$. Take $g=t,\lambda=t^5,U=t^{-30}$,
$\tau=\lambda^2g^2$ and finite fixed data field and imaginary exchange
coefficients $u,\chi$ in units of $\tau$. One may add
$(p-1)\lambda|1P\rangle\langle1P|$ on every physical bond for fixed
$p>0$, including the [balanced cubic choice](../d8_cubic_20261218/README.md).
The unmodified case is $p=1$. The smallness threshold can depend on these
controls. Bounded changes in $u,\chi$ are uniform on a compact set.

For all sufficiently small fixed $t>0$, all sufficiently large
$L\in b\mathbb N$ and all $T>0$, let $Z_*$ be the unrestricted partition
function of **one** periodic wall translate, with $L/b$ cells. Let
$Z_{\rm phys}$ sum the entire physical Hilbert space, with no restriction
on wall count, charge or $P,Q$ labels. Define

$$
 \delta=\frac{B\lambda^2}{2(b+1)},\qquad
 C_b=\frac{7b+3}{2}\log 8,\qquad v_T=2e^{C_b-\delta/T}.
$$

Then

$$
 0\le \frac{Z_{\rm phys}}{Z_*}-b \le (1+v_T)^L-1.                 \tag{1}
$$

The pressure per physical site $P=T\log Z/L$ therefore satisfies, after
the thermodynamic limit,

$$
 0\le P_{\rm phys}(T)-P_*(T)\le T\log(1+v_T)\le T v_T .
$$

Both limits exist by the finite-range boundary norm comparison with
open intervals, grouping $b$ sites in the selected system. The full
pressure has the same limit over all lengths. In particular a
$T^2$ coefficient in the selected pressure transfers, with the cell
pressure divided by $b$. In the other useful order of scales, along
$1/T\ge c L$ for fixed $c>0$, the error on the right of (1) is
$O(L e^{-c\delta L})$. Normalized by the positive $Z_*$, the **same
absolute** error holds for the trace with any insertion of norm at most
one when the reference sums its diagonal restrictions on the $b$
translates. One can use a charge rotation or a lattice translation.
Translation by a nonmultiple of $b$ has zero diagonal restrictions there.
This statement avoids division by a twisted trace that may vanish.

## Input from local rotations

Call a wall followed by $m_i$ bulk letters a cell of length
$\ell_i=m_i+1$. The wall locations are conserved, and a sector has cell
dimensions $d_i^{\rm Hilb}=2\cdot6^{m_i}$. A cell is good if
$\ell_i=b$. Write $r$ for the number of wrong cells,
$D_{\rm bad}=\sum_{\ell_i\ne b}\ell_i$ and

$$
 w_i=(\ell_i-b)_+,\qquad W=\sum_i w_i+\#\{i:\ell_i<b\}.
$$

For at least three walls remove weak data terms on wrong cells for the
moment. Restoring them costs at most $d_- b\tau W$ in the lower
bound, $d_-=(-u)_++|\chi|$, by the operator inequality and
$\sum_{\rm wrong}m_i\le b W$.
Use [MICRO, equation (1)](../d8_uniform_walls_20261207/MICRO.md).
The rotated operator is $\mathcal S I+K$ with

$$
 K=\sum_i(h_i+\lambda d_i)
       +\lambda\sum_X A_X+\lambda^2\sum_X B_X+\sum_X R_X .
$$

Here $P_i$ is the head-free, wall-$P$ data projector, $Z_i\le P_i$
also pins the available endpoints to zero, $q_i=1-P_i$ and
$f_i=P_i-Z_i$. We have $h_i\ge\Delta q_i$, $\Delta=1/2$,
$d_i\ge a_p f_i$, $a_p=\min(1,p)$, and both vanish on $Z_i$.
Each $A_X$ kills $\prod_{i\in X}P_i$ on both sides, each $B_X$
kills $\prod_{i\in X}Z_i$ on both sides. The weighted sums
$\sup_i\sum_{X\ni i}|X|\|A_X\|,\sup_i\sum_{X\ni i}|X|\|B_X\|$
are bounded by $a_1,b_1$, and
$\sup_i\sum_{X\ni i}\|R_X\|\le\eta=o(\lambda^2)$.
Labels remember the generating edges, so deleting terms crossing the
end cuts gives the identical operator on each shared ordered run.
The scalar cost is at least
$2\lambda N_0+B\lambda^2 W$ relative to the target, where $N_0$ counts
adjacent walls. These are precisely the local and scalar inputs of
MICRO. No estimate of a logical spectral gap enters.

For clarity, here is the change needed for $p\ne1$. The extra diagonal
projector is zero at a missing flank. Upper wall rotation changes its
sum by $O_p(\lambda\sqrt{\lambda/U})$ in cell norm, by the same
bounded-support commutators near a wall. Include its unrotated part in
the first coefficient. On all data it changes only the right pin to
weight $p$ (a one-bit interval has total weight $1+p$). Subtract the
new on-cell counts. The difference still annihilates the local data
block, including for a $Q$ at the next wall. Its data-to-carrier
matrix element is zero. Thus the second-order pair scalar and $B$ are
unchanged. In the pin rotation the reduced inverse has norm at most
$1/a_p$. All seed ranges are as before, with finite constants depending
on $p$, so the commutator disk of MICRO still gives the stated
$o(\lambda^2)$ residual. With one or two walls the same nonnegative
first-order form and bounded second-order term give
$E\ge-O_p(\lambda^2)-d_-\tau L$. With zero walls $E\ge-d_-\tau L$.
The target trial has $E_*\le-\kappa\lambda^2L+L\eta/b$.
Consequently for at most two walls the ground margin is at least
$\kappa\lambda^2 L/4$ at small $t$ and large $L$. For $p=1$ one can
use the explicit smallness and length tests in MICRO throughout.

## Local Gibbs comparison

Take $\lambda\le\Delta$ and
$2\lambda(a_1/\Delta+b_1/a_p)\le1/2$. These tests hold at sufficiently
small $t$. Keep all the on-cell costs and delete any set of crossing
labels, possibly none. In the exact Gibbs state of the remaining
operator define

$$
 y_i=\Delta\langle q_i\rangle +a_p\lambda\langle f_i\rangle,
 \qquad
 H_{ij}=2\sum_{X\ni i,j}
   \left(\lambda\|A_X\|/\Delta+\lambda\|B_X\|/a_p\right).
$$

Use **all** the original labels for $H$. It is symmetric nonnegative
entrywise, with row and column sums at most $1/2$. Replace cell $i$ by
its pinned all-zero pure state tensor the exterior marginal. This loses
at most $\log d_i^{\rm Hilb}$ in entropy by subadditivity, preserves
every exterior expectation and saves at least $y_i$ in on-cell energy.
The absolute expectation of $A_X$ before or after is at most
$\|A_X\|\sum_{j\in X}\langle q_j\rangle$ using the original probabilities.
For $B_X$ use $\sum_{j\in X}\langle q_j+f_j\rangle$.
The Gibbs variational principle now gives the entrywise inequalities

$$
 y\le 2\eta{\bf1}+Hy+T\log(8)(b{\bf1}+w),\qquad
 y\le(4\eta+2Tb\log8){\bf1}+T\log(8)(I-H)^{-1}w.
$$

The last term matters for very long cells. Taking a maximum over all
cell dimensions would charge their entropy at every cut.

For $d$ distinct oriented cuts, let $I_d$ be their distinct left
endpoints. Every deleted label contains such an endpoint. In the
uncut or cut Gibbs state the absolute expectation of the deleted sum
is at most
$\eta d+\tfrac12\sum_{i\in I_d}(Hy)_i$.
Since $\|H(I-H)^{-1}\|_1\le1$, the free energies
$\mathcal F=-T\log Z$ satisfy, by the variational principle in both
directions,

$$
 |\mathcal F(K)-\mathcal F(K_{\rm cut})|
 \le 2\eta d+\frac{T\log8}{2}\left(bd+\sum_i w_i\right).          \tag{2}
$$

On a singleton of length $\ell_i$ the free energy is bounded below
by $-\eta-T\ell_i\log8$ and above by $\eta$. The lower bound follows
by absorbing the $A,B$ forms in the on-cell costs and using the dimension
bound, and the upper bound uses the pinned trial.

## Gluing and counting

For $r>0$ cut all edges incident on a wrong cell. Keep the same good
runs in a target ring and fill its other sites with
$s=D_{\rm bad}/b$ target singletons. The divisibility requirement is
only on the **total** replacement length. Cut this target between all
the resulting parts. The [gluing counts](../d8_uniform_walls_20261207/GLUING.md)
are $d_{\rm wrong}\le2r$, $d_{\rm target}\le r+s$,
$d_{\rm wrong}+d_{\rm target}\le5W$, $r+s\le3W$ and
$W\le D_{\rm bad}\le(b+1)W$. Since the shared free energies cancel,
(2) and the singleton estimates imply

$$
 \mathcal F_{\rm wrong}-\mathcal F_*
 \ge 2\lambda N_0+
     \big[B\lambda^2-13\eta-d_- b\tau-C_b T\big]W .
$$

Indeed the entropy charge in units of $T\log8$ is at most
$(5b+1)W/2+(b+1)W$. Take $13\eta+d_- b\tau\le B\lambda^2/2$.
Then the right side is at least
$(\delta-C_b T)D_{\rm bad}$ using the two length inequalities
separately. For zero, one or two walls mark the entire ring,
$D_{\rm bad}=L$. The ground margin above and the dimension bound
$8^L$ give the same free-energy estimate.

There are $b$ perfect translates. For a defective pattern mark all
$D_{\rm bad}$ sites in wrong cells, and record the wall-vs-bulk bit
on every marked site. Each unmarked interval starts at a good wall
and is filled uniquely with length-$b$ cells. This is injective even
with no unmarked site. Consequently at most
$\binom{L}{D_{\rm bad}}2^{D_{\rm bad}}$ patterns have a given positive
marked length. Summing their partition-function ratios yields (1).
For an insertion use trace duality on each positive Gibbs block.

## Reproduction and checks

Run `python3 -B check.py` here (standard library, about ten seconds).
The script checks encoding and decoding on all 364,544 binary wall
patterns for $(b,L)=(4,12),(4,16),(5,15),(6,18)$ and tests both
budgets and the multiplicities. Run
`python3 -B ../d8_uniform_walls_20261207/micro_check.py` for rational
sufficient conditions at $p=1$. The entropy argument is analytic.
Written and checked by OpenAI Codex (GPT-6), December 18, 2026.
These are same-model checks without independent or human review.
