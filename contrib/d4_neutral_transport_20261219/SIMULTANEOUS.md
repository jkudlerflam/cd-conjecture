# Comparable penalties at the three-state boundary

## Result

**[Computer-assisted proof.]** In the
[full-source model](ALL_SOURCES.md), use a **single**
large parameter $V$ and bond
$$
        V(P_Q+H_{YX})+\sqrt V D+K .                             \tag{19}
$$
Here $P_Q$ is the normalized wrong XY projector,
$H_{YX}$ is positive on the complement of the normalized
pure wall $\Omega$ in YX and zero on $\Omega$, and the
matrices $Q,\Omega$ are invertible. Keep both assumptions
on $D,K$ there, including scalar compression of the sum
of $D$ on all regular states. Take $V\to\infty$ at
fixed ring size. This is still one-site invariant,
nearest-neighbour and Hermitian on four states.

For maximally entangled $Q,\Omega$ and
$H_{YX}=z(I_{YX}-P_\Omega)$, **one constant** $C<\infty$
works for every $0<z<\infty$ in
$$
             \|\mathcal R(M)\|_F \le C\ell .                    \tag{20}
$$
Use the same mean interior step and spectator error as
in [the two-path bound](VIRTUAL.md). This estimate controls
the **whole** residual. The read table of strength $\kappa$
with any neutral step, even a stationary one, must have
$\|M-T\|_F+C\ell\ge\kappa$ by the [direct
obstruction](ERROR.md). This remains true for limits of
sources and ratios in the computed coefficient. Uniform
convergence in $V$ for varying ratios is a separate question.

At an open dense full-measure set of the general fixed
high tests in (19), (20) holds with a test-dependent
constant. The same generic statement applies within the
scalar excited-wall family $H_{YX}=z(I_{YX}-P_\Omega)$
for each fixed $z>0$. A criterion to test other individual
cases is given below. These are restrictions on a
particular transport program. No charge bound for general
four-state chains follows.

## The additional intermediate states

The regular space is unchanged, being the intersection of
the same kernels. The bounded coefficient is the compression
of $K$ minus the second return through the inverse of the
high sum on its complement by fixed-size Schur elimination.
The [reduction of the bond](ALL_SOURCES.md#reduction-of-the-bond)
on regular inputs still removes both-site flips of equal
groups, gradients and the direct head shifts at order
$\sqrt V$. The intermediate YX now has **all four states**.
Thus the wall erasure $G$, formation $F$ and swap from an
allowed head can have arbitrary blocks there, subject to
wall cancellation in the pure component. The proof below
does not need that last condition. A group-preserving
change of a wall label cannot enter an interior step, since
the unchanged distant wall must return and the other move
already changes the interior group. A group-preserving
tilt on XY can still add only a direct step. As in the
[mask calculation](ALL_SOURCES.md#extra-paths) the two
remaining routes have independent spectator traceless
parts.

For the left intermediate use its four local sites
$X_0 Y_1 X_2 Y_3$. Put
$$
             H=P_{Q,01}+H_{YX,12}+P_{Q,23}>0 .
$$
Positivity follows since in the middle kernel the
left test has positive definite compression. Fix an
input head and an output X bit at site 1. The swap
takes that input to a vector $w\in\mathbb C^4$ on 12.
After the inverse, the output can come from a map
$G:\mathbb C^4\to\mathbb C^2$ erasing the wall on
12 (with the chosen site-1 output) or from a column
$a$ on the left spectator after contracting with
$\langle Q|$ on 01. The final head $b\perp Q$ contracts
23. This is the full analogue of (17).

There is an exact redundancy. For any bra $\langle u|$
on site 1, multiply $H$ on the left by
$I_0\otimes\langle u|_1\otimes\langle b|_{23}$.
The last test vanishes, the middle term gives an erasure
$G=(\langle u|\otimes I)H_{YX}$, and the first gives the
column $Q\bar u$ if $u$ denotes the ket. Applied to
$H^{-1}$ this combination has no spectator effect and
gives a direct step, since the output head is contracted
with an unchanged last bit. As $Q$ is invertible, this
eliminates $a$ freely. The remaining path, suppressing
its overall sign, is
$$
 T_{ij;b l}=\sum_{h,r,g,p}
        \bar b_{hr}G_{hg}\,(H^{-1})_{i g r,j p l}\,w_p ,       \tag{21}
$$
with $i,j$ spectator output and input, $l$ the incoming
bit, and $g,p$ the four-valued middle labels. Take the
adjoint, reverse the order and interchange X and Y to
apply the same calculation on the right. Direct steps
are preserved by this reversal.

## A full-column-rank test

Choose three basis heads $b$. Form the 18 bilinear
entries of $T_{01},T_{10},T_{00}-T_{11}$ over the three
heads and two input bits. These measure the spectator
error, with fixed norm equivalence on each chosen basis.
Multiply them by each of the ten quadratic monomials
in $w$. This gives a matrix with 180 rows and 160
columns, the latter indexed by one of eight $G$ entries
and one of twenty cubic monomials in $w$. Full column
rank suffices. Indeed it bounds
$\|G\|\|w\|^3$ by a constant times the leakage norm
times $\|w\|^2$, with fixed equivalences between
ordered and unordered tensor coordinates. Cancel the
latter factor when $w\ne0$. This bounds the whole
remaining mean by the leakage. Summing over the finitely
many fixed inputs and outputs and using both orientations
proves (20) for that choice of tests.

This criterion is algebraic after clearing denominators.
One may also project a four-element basis onto $Q^\perp$
and use all four results in the rows, which gives the
same rank without choosing local frames. All entries
are then rational in the real and imaginary coordinates.
The displayed full-rank example below thus proves the
generic conclusion for both orientations. For clarity
the normalized rank-one projections can be parameterized
by arbitrary nonzero complex vectors divided in the
projector by their squared norm, and $H_{YX}$ by
$(I-P_\Omega)R(I-P_\Omega)$ with $R>0$. Nonzero polynomial
minors fail only on null sets by Fubini. These coordinates
give ordinary smooth local parameters with redundant
norms, phases and the unused blocks of $R$. In particular
the generic claim concerns the tests themselves.

## Exact Bell calculation

Maximally entangled projectors can be changed to singlets
successively along this four-site path by site unitaries,
choosing the next site after the previous one is fixed.
The input middle vector and output maps are arbitrary
and the direct form and spectator norms are unchanged
under these individual changes of basis. Use singlet
projectors on all three edges, middle cost $z(I-P_{\rm sing})$
and the three unnormalized triplet output bras. Write
$H'=2H$. Clearing the common denominator amounts to
using
$$
                       N(z)=8z(z+1)(H')^{-1}
$$
in (21). This is a quadratic matrix polynomial. The
[integer verifier](bell_high.py) interpolates it from
$z=1,2,3$, checking also 4. Indeed $H'N(z)=8z(z+1)I$
is then a polynomial identity of degree at most three.
The 18 leakage entries are only affine in $z$. Let the
multiplied matrix be $A+zB$.

The verifier splits its nonzero pattern into ten blocks.
It selects a square row minor of each at $z=1$ and
recomputes all ten minor polynomials exactly by integer
elimination and finite differences through their row
degrees. For each the constant coefficient is nonzero
and all nonzero coefficients have the same sign. This
proves full rank for every $z\ge0$ of the cleared matrix.

### Uniformity for large ratios

The unmultiplied leading leakage tensor has rank eight.
It keeps that rank after adding the four independent
direct-space tests on the **leading spectator mean**.
Indeed on triplets $00,01+10,11$ a direct output has
rows $(d_0,0),(d_1,d_0),(0,d_1)$ as a function of
the last bit. Use those four relations. The verifier
checks both ranks over the rationals and verifies that
all four mean tests are affine after clearing. Thus
their leading coefficients factor linearly through the
leading leakage entries.

In particular $\operatorname{rank} B\le80$ after multiplying
by the ten monomials. The verifier also gives
$$
                \operatorname{rank}
                 \begin{pmatrix}B&A\\0&B\end{pmatrix}
                      \ge240
$$
by reduction modulo 1000003. The left side equals
$\operatorname{rank} B+160-
\dim\{v\in\ker B:Av\in\operatorname{ran} B\}$
by solving the two kernel equations. Hence the indicated
set is zero. The minimum singular value of $A+zB$
is therefore bounded below uniformly. Otherwise, by
continuity and full rank at finite $z$, there are
$z_j\to\infty$ and unit $v_j\to v$ with
$(A+z_jB)v_j\to0$. Dividing by $z_j$ gives $Bv=0$,
and projecting off the range of $B$ gives
$Av\in\operatorname{ran}B$, a contradiction.

Consequently $\|G\|\|w\|$ is bounded by the cleared
leakage uniformly. The four cleared mean tests have
constant parts bounded by $C\|G\|\|w\|$. Their linear
parts are controlled by the full leakage and its
constant part by the factorization just proved.
This controls the distance to the direct space with
a constant independent of $z$. Undoing the common
denominator proves (20).

## Reproduction

Run `python3 bell_high.py` with assertions enabled,
standard library only, under a second. It prints [the
block degrees and ranks](bell_high.txt). All acceptance
tests are exact. Codex GPT-6, 2026-12-19. No independent
review.
