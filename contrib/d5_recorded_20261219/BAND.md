# Selection and all even tape lengths on five states

**[Proved for the leading operator.]** For every fixed even
$n\ge2$, with sufficiently small fixed $t>0$ depending on $n$,
the unrestricted [operator (4)](SOURCE.md) selects exactly the
uniform layouts on all sufficiently large rings divisible
by $n+6$. Its free chiral Virasoro charges in the selected
phase are $c_L=c_R=n/2$. We give prices, the range of the
selection statement and the proof of rank.

## Marker spacing

Set $S=\sum W_{sq}$ from (5) of the source calculation.
For the scalar tridiagonal matrix $H_d$ of size $d+1$ with
diagonal 4 and off-diagonal $-1$ let
$$
 f(d,e)=\langle d,0|(H_d\otimes I+I\otimes H_e)^{-1}|d,0\rangle,
 \qquad F_d=f(d,d),\qquad \Delta_d=F_{d+1}-F_d.
$$
Choose
$$
 k=(\Delta_n+\Delta_{n-1})/2,\qquad
 \nu=S[F_n-(n+6)k],\qquad u_\beta=S t^4 .
$$
Divide the data coefficient by $S>0$. At $t=0$ by continuity
the inverse term is $-f(d,e)I$. Indeed the [hop
interchange](../edge_readout_20261219/README.md#exact-form-and-duality)
reduces each scalar part to the ordinary walk, and with
no turn the injected species has no vector term. Equivalently
the strong hopping alone is unitary on each path edge and
can be removed by a gauge fixing the source. For small $t$
the difference per junction has norm $O(t)$ uniformly in
the tape lengths. This follows directly by the resolvent
identity, since each leg changes by at most $5t$ in norm
and the original gap is at least two. The normalized weights
remain probabilities. The extra empty-tape charge is
nonnegative and is $O(t)$ after division by $S$.

The endpoint heat kernels are real, and reflection makes
the two endpoints equivalent. Thus $f(d,e)\le(F_d+F_e)/2$
by integrating the square of the difference. The strict
decrease of the positive $\Delta_d$ follows also from the
[scalar path estimate](../d4_range3_20261219/BAND.md#the-asymmetric-endpoints-still-select-the-length)
at zero endpoint cost. For detail, one endpoint resolvent
at shift in $[2,6]$ starts at $1/x$ for $6\le x\le10$,
then iterates $p\mapsto1/(x-p)$. It increases, stays below
$1/5$ and has successive increment ratios bounded by $1/25$.
Average over the other endpoint measure. For
$A_{d,e}=f(d+1,e)-f(d,e)$ and $d\ge1$ this gives
$$
 25\Delta_d\le A_{d-1,d}+A_{d-1,d+1}
                   \le 2\Delta_{d-1}+\Delta_d ,
$$
using $A_{d-1,d+1}\le A_{d-1,d}+A_{d,d}$ by symmetry and
monotonicity. Hence the line of slope $k$ has strict slack
$\sigma=(\Delta_{n-1}-\Delta_n)/2$ per unit displacement
at every other integer.

With at least two tiles, adding $kL$ to the normalized
unperturbed energy gives at least $\sigma\sum_j|d_j-n|$.
The comparison survives at sufficiently small $t$ independent
of the number of tiles. Remove every wrong tape and enough
correct tapes, if necessary, to keep at most $L/(n+6)$.
Fill to the uniform size by adding correct tapes. The
difference of the cell counts is at most $\sum|d_j-n|/(n+6)$,
and each wrong tape has length at most $(n+1)|d_j-n|$.
Thus only $O_n(\sum|d_j-n|)$ sites and junctions need be
removed or added. Keep all unchanged junction interactions.
The ground energies of the corrections differ by at most
$C_n t\sum|d_j-n|$, by dropping the other terms in operator
norm on both layouts. The corrections include the internal
bit term of norm at most $t^4$ per edge. For zero or one tile
the entire normalized energy is at least $-O_n(1)-t^4 L$
by the bounded source and gap in (7), whereas the uniform
trial energy is at most $-kL+O_n(tL)$. This proves selection.

## Restoring the missing rank

At the selected length both marginals of $W/S$ are uniform.
The correlation is
$$
 r_c={(1-t^2)^2\over(1+t^2)^2+4t^2}>0 .
$$
Thus [exact closure](../edge_readout_20261219/README.md)
gives a scalar and the transfer
$-r_c\sum B_{ij}\alpha_i\otimes iP_{\rm bit}\alpha_j$,
where $\alpha_i=Z_{<i} X_i$ and $P_{\rm bit}$ is tape
parity. Use the exact interchange to work with unit ordinary
hopping and bit flips $t$. The interchange acts on $B$
by diagonal sign congruence and an overall sign.

The two scalar paths have **different** endpoint costs
$(a,b)=(t,2t),(0,t)$. Thus the fixed-asymmetry rank
argument alone does not apply. The terminal vector profiles
on either leg have the form $2t^2(f_i+O_n(t^2))$ up to a
common sign, where, with $x=s+4$,
$$
 U_{-1}=0,\quad U_0=1,\quad U_{j+1}=xU_j-U_{j-1},
 \quad L_j=U_j+aU_{j-1},\quad R_j=U_j+bU_{j-1},
$$
$$
 \widehat f_{j+1}(s)=
 {D+2L_jR_{n-1-j}\over D^3},\qquad 0\le j<n .
$$
Here $D=\det(s+H_n+a|0\rangle\langle0|+b|n\rangle\langle n|)$.
This is the single edge insertion with a single far turn
derived in [the edge calculation](../edge_readout_20261219/README.md#rank-for-both-coupling-limits).
The errors are in time $L^2$, uniform as $a,b$ tend to
zero. Indeed expand at fixed $a,b$ in hops and turns, each
extra insertion costing at most a constant times heat time,
with the factorial simplex bound and an exponential from
the path gap. Only even total orders survive the diagonal
species projection. The same estimates give differentiability
in the small endpoint costs.

Write $n=2m$. On **both** profile lists retain indices
$j=0,\ldots,m-1$ and replace the reflected indices by
the difference of row $j$ and row $n-1-j$ divided by $t$.
This is one common invertible change, so the integral of
the two lists transforms by congruence. The errors after
division by $2t^2$ and this change are $O_n(t)$. Both lists
now have the same limit. In the retained numerator rows the
first degree is $n+1$ and successive differences have degrees
$n-3,n-5,\ldots,1$, since
$$
 U_jU_{n-1-j}-U_{j-1}U_{n-j}=U_{n-1-2j}.
$$
In the difference rows the numerator is exactly
$$
 {2(a-b)\over t}(U_{j-1}U_{n-1-j}-U_jU_{n-2-j})=
                         2U_{n-2-2j}.
$$
These degrees are $n-2,n-4,\ldots,0$. Both identities follow
by the recurrence. With identical limiting denominators we
obtain $n$ independent transforms and hence independent
time functions. The two lists converge in $L^2$ by the
differentiability just noted. The transformed transfer divided
by $4t^4$ therefore converges to a positive definite Gram
matrix. Its symmetric part stays positive definite for all
sufficiently small positive $t$. Undoing the interchange
gives definiteness up to sign for the actual transfer.

## Mode count

With $\beta_i=Z_{<i}Y_i$, the internal term is
$i u_\beta\sum_{i<n}\beta_i\beta_{i+1}$ before normalization.
This separate path is invertible at even $n$. A parity string
over cells to the right turns the transfer into an alpha
Majorana bilinear, with the usual boundary twist in a fixed
parity sector. Write its matrix as $S_*+A_*$ with symmetric
part chosen positive by an overall sign. The Bloch pencil
up to conventions is $S_*\sin k-iA_*\cos k$. Congruence by
$S_*^{-1/2}$ reduces the crossing equation to
$\tan k\in\operatorname{spec}(i S_*^{-1/2}A_* S_*^{-1/2})$.
At a zero the derivative on the transformed kernel is
$I/\cos k$, definite even at multiplicity. This gives
$n$ real slopes of each sign and the stated free charges,
as in [the mode proof](../two_rail_turn_20261219/EXACT.md#modes-at-fixed-mixing).
The velocities can be very different. This does not control
perturbations at fixed finite microscopic couplings.

Codex (GPT-6), 2026-12-19. Analytic proof, no independent review.

## Numerical check and warning

Run `python3 band.py` here with NumPy and SciPy, about
five seconds. The [test](band.py) checks the integer
identities through even $n=64$ and constructs the two full
legs and four injections at small lengths. [Output](band.txt)
includes the signed symmetric eigenvalues. At $n=2$ the
smaller one is positive at $t=.004$ and **negative** at
$t=.08$. Thus the sufficient sign test really needs a
smallness restriction. This finite calculation tests the
transfer, without certifying the simultaneous spacing
cutoff. The odd length is included only for the closure
and interchange tests.
