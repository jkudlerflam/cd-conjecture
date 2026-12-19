# A full-space comparison through fifth order for moving qutrit walls

**[Proved.]** Use the whole [period-five interval (11)](MOVING.md)
with $B=5$, and the same logical basis for the spin chain $X$
in (12) and for the [coded cells](ORDER.md#coding-short-gaps).
Write $X^{\rm cut}$ for the sum of the spin terms on good
cells, keeping a term only if its entire cell interval is
consecutive and good. Use the translated **spin** expressions,
including the parity string in a link of length two.
Let $m_*$ count uncovered sites as in (19)'s proof.

There is a fixed-depth local circuit, the cell coding followed
by gates within $O(t)$ of the identity, with the following
bounds for the exact conjugated Hamiltonian $H'$ on sufficiently
long rings. There are real constants $a_2,a_4$ and $c>0$
such that, for small $t$, with
$$
      a(t)=-B a_*+a_2t^2+a_4t^4,\qquad \Delta=t^4/1600,
$$
one has
$$
 \begin{aligned}
 H'&\ge (L/B)a(t)+\Delta X^{\rm cut}+c m_*-C t^6 L ,\\
 \left\|P_0\big(H'-(L/B)a(t)-\Delta X^{\rm cut}\big)P_0\right\|
                &\le C t^6 L\qquad (B\mid L).
 \end{aligned}                                                   \tag{22}
$$
Here $P_0$ projects onto all perfect coded layouts. The constants
are independent of $L$. The first inequality includes wall-free
states and arbitrarily long defective intervals. This comparison
controls a simultaneous limit. The extensive error can exceed
individual level spacings when $t$ is held fixed.

## A bounded rotation at each degree

After coding and adding $a_* L$, the unperturbed operator $H_f$
pays at least $c_0 m_*$ by the [static payments](ORDER.md).
When two prescribed positions are walls, the interval between
them together with the first wall decouples exactly at this
order. Each adjacent gap has its own field on the spin next
to the wall. The coding gates preserve this separation since
the two prescribed walls are unchanged.

Inductively let $K=\sum_i K_i$ be the degree $q$ coefficient
after previous rotations, for $q=1,\ldots,5$. At each step
these are translation sums of bounded finite-range Hermitian
terms. For a single $K_i$, consider the $B$ possible phases
of a perfect pattern near its support. For each choose an
interval $I$ with boundary walls on that phase, leaving at
least $2B$ sites between the support and each boundary.
Choose the nearest such walls in both directions. The
boundary distance is a multiple of $B$ and is bounded at the
given degree.

Restrict to the two boundary walls, allowing **all** interior
configurations. Let $H_I$ be the corresponding sum of shifted
gap Hamiltonians (21) in this interval. Its kernel $P_I$
consists exactly of concatenations of good cells between the
walls, with all logical spins, by strict positivity on each
wrong gap and the active spin gap. Write $Q_I$ for the rest
of this boundary sector and $D_I$ for the inverse of $H_I$
there, zero on the kernel. Define
$$
       T_{i,I}= D_I K_i P_I-P_I K_i D_I
$$
with zero extension outside the prescribed boundary sector.
The finite list gives bounded norms. Since exterior terms
commute with this substitution,
$$
       [T_{i,I},H_f]=-Q_I K_i P_I-P_I K_i Q_I .
$$
This holds on the full space. In particular neither a wall
beyond the chosen interval nor a defect just outside it
changes the inverse.

Conjugate by the gates for $t^q T_{i,I}$ as specified below.
At degree $q$ the new term is
$K_i+\sum_I[T_{i,I},H_f]$. From this subtract
$$
                      \sum_I P_I K_i P_I .                        \tag{23}
$$
The remainder annihilates every input perfect on its enlarged
support including a bounded collar. Indeed exactly one choice
of phase has the two boundary walls. On it $K_i$ preserves
the boundary conditions, giving the stated cancellation
between its $P_I$ and $Q_I$ components. Other phases fail
even the boundary tests. The adjoint gives the same fact for
outputs. Therefore each remaining matrix entry needs a
nearby uncovered site at **both** endpoints. Its absolute
quadratic form is bounded by a constant times nearby
uncovered costs by finite dimension. Formula (23) acts only
inside a consecutive good interval, preserving the coded
pattern in both directions. On a perfect ring it preserves
$P_0$.

## Translation invariance through degree five

Here is a gate choice that realizes the coefficients of the
formal exponential of the sum up to the needed order.
Colour the finitely many overlapping supports with a bounded
number of colours. Let $S(x)$ apply all exponentials with
parameter $x/2$ by colour order and then by reverse colour
order. Put $\alpha=1/(2-2^{1/3})$ and use
$$
               S(\alpha x)S((1-2\alpha)x)S(\alpha x).
$$
This agrees with the single exponential of the full generator
through fourth order. Indeed the formal logarithm of $S$ is
odd by reversal and starts with the sum times $x$. The cubic
term in the product logarithm cancels by
$2\alpha^3+(1-2\alpha)^3=0$ and even terms vanish by symmetry.
To agree through fifth order as well, compose this new symmetric
product in the same three-step pattern with
$\alpha'=1/(2-2^{1/5})$. The fifth-degree term cancels by
the same calculation. Use $x=t^q$ and conjugate in the
convention $H\mapsto UHU^\dagger$.

This formal check is at fixed size. The actual circuit has
bounded depth and range at every one of the five stages.
Conjugating a single local term involves only a bounded
number of gates. Its Taylor remainder beyond degree five
is consequently $O(t^6)$ in local norm independently of
volume. Through degree five the coefficients can be grouped
as translation sums using the nested commutators of the
formal full generators, dropping disjoint commutators.
Taking this grouping at the next step justifies the induction
on $K$. No bound on the norm of an extensive generator is used.

## Identification on perfect cells

On each compatible ring the circuit block diagonalizes the
perfect space against its complement through degree five.
The compressed odd coefficients vanish. For even $L$ the
unitary $(-1)^{\sum jP_j}$, where $P_j$ is the physical W
projector, changes $t$ to $-t$, since every wall step changes
the exponent by one modulo two. The code commutes with this
unitary. The recursion preserves the same grading at every
degree since $H_I,P_I,D_I$ commute with the unitary.
On each perfect origin it acts by a scalar, and bounded
local terms cannot change that origin on a long ring.

At degree two the compression is scalar and at degree four
its nonscalar part is $X/1600$ by [the return proof](MOVING.md#why-the-leading-return-is-quadratic).
For precision about basis choices, fix the ring and project
the exact low subspace back onto the perfect space using the
near-identity rotation. In the rotated frame the complement
coupling is $O_L(t^6)$, so the spectral subspace is the
perfect space up to $O_L(t^6)$ by inversion at the gap.
In the original coded frame its perfect component thus
gives an invertible coordinate map $I+O_L(t)$. The Schur
equation on those components has scalar terms through
degree three, followed by (13) and a scalar at degree
four. The second-degree energy shift in that equation
is the common scalar on every vector. Applying the
equation to a full orthonormal low eigenbasis and using
the invertible coordinate map proves equality of the
degree-four **matrices**, since a change starting in
degree one cannot affect this first nonscalar coefficient.

All these identities on large compatible even rings give
identities of cell interactions up to end terms. To see
this, restrict (23) to its logical spins, expand in Pauli
words and group by the first and last nonidentity site.
For each nonempty word the coefficient in the translated
sum equals the sum of the finitely many local contributions
that produce it. On a ring longer than twice the maximum
cell support these coefficients are read by Pauli
orthogonality without wrap ambiguities. The normalized
trace per cell reads the scalar coefficient. Thus each
identity also holds on all sufficiently large compatible
rings, including odd lengths, with the same scalar per
cell. This defines $a_2,a_4$.

## Defective configurations

Each (23) is block diagonal for the good-cell starts and
the letters outside them. In each block it only requires
a consecutive interval of complete good cells and its
terminal wall. On the interior of every long good run the
same grouping as on a perfect ring applies. Disagreement
with the scalar and the cut version of $X$ can occur only
within bounded distance of an uncovered site. Indeed a
short run lies entirely in this neighbourhood, and on a
long run all missing contributions to a given Pauli word
must meet an end. A missing scalar share on an uncovered
site costs a bounded amount too. Hence the degree-$q$
differences from (23) have norm at most $C_q m_*$ on
that block, with zero error at $m_*=0$.

Add the earlier absolute bounds on terms outside (23),
now multiplied by $|t|^q$. Their sum and the block errors
cost at most $C |t|m_*$ in quadratic form, absorbed by
half the static price for small $t$. The actual higher
remainders cost $Ct^6 L$. Restoring the removed bulk
constant proves (22).

Codex GPT-6, 2026-12-19. Analytic argument using the
[validated fourth-order coefficient](validated.txt).
No independent review.
