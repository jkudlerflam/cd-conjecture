# Moving the second wall energy cannot combine the signed mirror windows

**[Proved, leading band.]** The order of parameter choices
in the [signed reflected walk](MIRROR_SIGNED.md) can be
strengthened. For any even $n=2r\ge2$ take $D$ sufficiently
large depending on $n$ and $0<g<g_*(D,n)$ for some
positive upper bound. Then **simultaneously for every
wall gap $b>0$** the entire classification holds.
There are exactly $r$ disjoint open charge-one
intervals in $\eta\ge0$, each with one double-zero
weight, two quadratic boundaries and otherwise four
simple zeros. No other weights give gapless leading
data. In particular the wall gap can be chosen after
the ordinary species separation and read, even extremely
small or large compared to either. All microscopic
assumptions and the fixed-ring limits of that theorem
are retained. The wall gap and signed weight are fixed
before taking those limits.

We first prove uniformity for the derivative transfer,
then show why taking a small nonzero read is a uniform
perturbation **in suitable coordinates**. Ordinary
additive matrix estimates alone do not suffice for
arbitrarily large $b$.

## Bounded wall gaps

For $b$ bounded away from zero and infinity the earlier
proof is uniform by compactness. For $b\to0$ divide
the weight by $b$ and write it as
$$
   (1-e^{-bs})/b-t e^{-bs},\qquad t=(\eta-1)/b .
$$
The two Gram coefficients tend to the weights $s,1$
by convergence with the first moment in (24). At
$b=0$ the pencil is positive definite in both
coefficients and the signed weight $s-t$ has just
one sign change at each positive root. Thus exactly
the proof of (22) gives simple, positive centers and
a nonzero coupling. The rest of the proof of (23)
applies, with $t$ now on the whole real line after
compactifying by $1+|t|$. The negative end gives a
definite Gram too. In particular the widths in $\eta$
for $b\to0$ are asymptotic to positive constants times
$b/D$ in the derivative problem.

## Growing wall gaps

Use [the fast-wall notation](FAST_WALL.md), in particular
$\delta=1/D$, $\eta_j$ the centers of $A-\eta C$,
and $v_j$ the $A$-normalized kernel vectors.
In the paired order after rescaling the two lists
of profiles are $(f,R)^t$ and $(R,f)^t$, with
$$
       R_i=D^{2i-1-n} f_{n+1-i},\qquad 1\le i\le r .
$$
This notation stacks two columns. Common nonzero
factors are suppressed. The transfer is the signed
integral of the second column times the transpose of
the first. Write $R=L f+Z'$ with the only nonzero
column of $L$ given by
$$
            L_{ir}=D^{2i-1-n}A_{n+1-i}/A_r.
$$
Apply the inverse of the block matrix with diagonal
$I$ and off-diagonals $L$ to both lists, a real
congruence of the Bloch matrix. This inverse commutes
with block interchange, and maps the first list to
$$
       \binom{f}{0}+
       \begin{pmatrix}I&L\\ L&I\end{pmatrix}^{-1}
                     \binom{0}{Z'} .
$$
In $Z'$ every common $F$ of (24) has cancelled.
The last entry is $\delta Z$ of (26). The others
have ordinary $L^2$ norm $O(\delta^3)$. In
$L^2(e^{-bs}ds)$ all entries are
$O(\delta\theta s_r/\sqrt b)$ by (24).

To locate the windows, at any $\eta\ge0$ use the
same additional row transformation on both halves.
Its rows are $v_i^t/\sqrt{1+\eta/\eta_i}$. Its
operator norm is bounded by
$$
          C'\min(1,\sqrt{\eta_{r-1}/\eta})
$$
with the first bound at $\eta=0$. It gives the
transformed $f$ norm one per row for measure
$(1+\eta e^{-bs})ds$. In this norm the correction
after transformation is $O(\delta)$, since its
weighted part is at most a constant times
$\delta s_r/s_{r-1}=o(\delta)$. The ideal cross
block is diagonal with entries
$(1-\eta/\eta_i)/(1+\eta/\eta_i)$. Thus no Bloch
zero is possible except within
$|\eta/\eta_j-1|\le C''\delta$ of some center,
uniformly even beyond the last one. The windows
under test are disjoint by the diverging ratios.

At $\eta=\eta_j(1+\delta t)$ freeze this row
transformation at $\eta_j$, omitting the denominator
on row $j$. The inactive diagonal elements tend to
$+1$ or $-1$, and the critical diagonal element
equals $-\delta t$. The true main half differs from
$f$ by $O(\delta^2)$ in the transformed norm, since
$L=O(\delta)$. The other half on row $j$ is
$\delta(v_j)_r Z$ up to $O(\delta^2)$, and the
weighted part of its norm is $o(\delta)$. Thus
its signed pairing with the main row divided by
$\delta$ converges to
$$
             a=v_r\int H_v Z_*>0
$$
from (25)–(26). Taking subsequences for the unit
vectors suffices. The same complementary Schur
calculation as for (23) gives the normalized
determinant limit $4a^2 x-t^2$ with
$x=\sin^2 k$. Again there is coefficient and
first-derivative convergence on the fixed $t$
windows. In particular the endpoints in the
derivative transfer are
$\eta_j(1\pm2a/D+o(D^{-1}))$. The normalized
Pfaffian and endpoint tests give all the assertions
in this limit.

## Uniformity in the actual read

Here are details for the transition from the
derivative to the small read. For bounded wall gaps
use convergence in $L^2((1+s)ds)$ of the actual
profiles divided by $g$ at fixed $D$, as in (19).
This covers both coefficients of the small-gap
pencil and the ordinary ones on bounded intervals
away from zero.

For $b\ge1$ fix any sufficiently large finite $D$.
In the paired, rescaled and $L$-corrected coordinates
above let $P,Q$ denote the two halves of the first
actual profile list, divided by $pg$. We may assume
the second list is $(Q,P)^t$. Indeed the orthogonal
involution of (16)–(18) is analytic near $g=0$ with
limit edge reversal. The ground reflection in the
normalized endpoint identification is analytic and
its action on the Majoranas at zero read is ordinary
reversal. Equivalently take the two profile lists
divided by $g$ and solve for the involution by their
ordinary Gram, invertible at zero for large fixed $D$
by (20) and independence of the full limiting list.
Choose orthonormal bases of its two eigenspaces by
projecting and orthonormalizing the limiting bases.
This change tends to the identity and can be made
before the paired rescaling. All subsequent paired
changes commute with the interchange. At $g=0$ use
the derivative lists.

For **each** sign, consider the $r$ functions in
$P\pm Q$. Their Taylor coefficient columns through
degree $2r-2$ introduce new directions only at
$$
             1,\ 2,\ 4,\ldots,2r-2
$$
with just degree one when $r=1$. More precisely
the column at zero is zero. Through degree $l$
all columns are in the image of the spin axis
and the first $\lfloor l/2\rfloor$ edge axes
under a common linear map for that sign. The terminal
powers are scalar plus vector by the resolvent
recursion. Occurrence of edge $i$ requires a walk
out and back of at least $2i$ steps. Rotation,
projection, reflection into a sign space and the
fixed coordinate changes are linear maps of those
columns. The scalar part vanishes in the contraction
with the turn.

At zero read the indicated columns are independent.
To see this before the $L$ correction take $f\pm R$.
By (24), their first column is proportional to
$(A_i\pm D^{2i-1-n}A_{n+1-i})_{i\le r}$ with last
entry nonzero. Each $w_i$ first appears at degree
$2i$ with nonzero coefficient, and all reflected
$w_{n+1-i}$ start later than $2r-2$. The triangular
claim follows, including after the invertible
correction. Hence for small $g$ the designated
columns stay a basis. By the dimension bound all
intermediate columns lie in the span already
reached.

Make a further change tending to the identity
separately in each sign space, matching these $r$
columns exactly to their derivative values. This
single paired congruence is independent of $b$.
In either sign space the first $l$ designated
columns then have the same span as the corresponding
columns for $f$. Indeed the correction takes
$f\pm R$ to $f\pm(I\pm L)^{-1}Z'$ and $Z'$ starts
at degree $2r$. In the changed list used just
before (25), the first function thus vanishes
through degree zero and function $i\ge1$ through
degree $2i-1$ for both signs.

For clarity, if $z$ is any row combination, the
difference of the matched sign list from its
derivative list now satisfies
$$
 \|\mathrm{difference}(z)\|_{L^2(e^{-bs}ds)}
           \le o_{g\to0,D}(1)\sqrt{z C z^t}
                        \qquad\text{uniformly for }b\ge1 .       \tag{27}
$$
Here $D$ is fixed and $C$ is the derivative Gram
of $f$ with the fast weight. In fact for $b\to\infty$
at fixed $D$ use the changed basis and divide its
rows at time $x/b$ by $b^{-1},b^{-2},b^{-4},\ldots,
b^{-(2r-2)}$, respectively, with the one-row
convention above. The rescaled derivative list
of $f$ tends to nonzero multiples of the corresponding
monomials in $L^2(e^{-x}dx)$ by (24). The rescaled
differences tend uniformly to zero with $g$ by
Taylor's bound and the exact vanishings. The required
derivatives of each difference tend uniformly to
zero on the half-line by the separated excited heat
contours at fixed $D$. These two estimates prove
(27) by the positive monomial Gram. For bounded
$b$ at this $D$ use compactness. An analogous estimate
with $A$ in place of $C$ holds in ordinary norm.

Consequently the normalized errors for **all** the
row transformations used in the large-gap proof,
including the frozen ones on the critical windows,
tend to zero uniformly in the gap and weight as
$g\to0$ at fixed $D$. Indeed those rows have bounded
$A+\eta C$ norms. Choose $g_*(D,n)$ small enough
to make these errors at most $D^{-2}$ and impose
the same tolerance for the two coefficients of the
bounded-gap pencil for $b\le1$. Enforce also the
strict spacing test from (20). Uniformity of the
remaining determinant argument follows by contradiction
along any $D\to\infty$, passing to a subsequence on
which $b$ tends to zero, a finite positive limit
or infinity. The new errors are $o(\delta)$ in
each block, so the same determinant and Pfaffian
limits and strict tests apply. This proves the
simultaneous claim.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
