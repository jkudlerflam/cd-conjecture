# Selection and leading Virasoro charges for qutrits

Use [the physical interaction](README.md#literal-interaction) and
[its reduction](LOW.md). Fix any even $n\ge2$. Let $H_d(a,b)$
be the scalar path on cuts $0,\ldots,d$ with hopping $-1$,
diagonal 4 and extra costs $a,b$ at $0,d$ respectively. At
$d=0$ both apply. At zero mixing take
$$
 \begin{split}
 L_d&=H_d(0,\eta),\qquad R_l=H_l(-\eta,0),\\
 f(d,l)&=\langle d,0|(L_d\otimes I+I\otimes R_l)^{-1}|d,0\rangle,
 \qquad F_d=f(d,d).
 \end{split}
$$
The opposite costs lie at the two **source** ends.
Use sufficiently small $\eta>0$ at fixed $n$, at most $1/16$.
Take
$$
        \kappa=F_{n+1}-F_{n-1},\qquad \nu=2F_n-(n+7)\kappa.       \tag{4}
$$
On each sufficiently long fixed $L=(n+7)J$ ring take
$z\to\infty$, $K\to\infty$, then $x\downarrow0$ with
$g=x^{1/8}$.

## Elimination to the neutral space

The last gap in [the reduction](LOW.md#the-mobile-trajectories)
is positive at small $x,g$. The neutral block is $x^8$ times
$\nu m$ plus the internal beta term with coefficient $g^4$
inside the same brackets. Its coupling out consists exactly
of the launch (3) at each marker, of size $x^4$. In an
$O_L(x^8)$ energy window the inverse on the positive space
can be taken at zero with $O_L(x^8)$ error. For at least
two markers each launch into that inverse follows the
independent paths of the reduction up to $O_L(x)$, including
all their $g$ terms. This follows by applying the resolvent
identity to the active columns, whose error is $O_L(x)$,
with bounded inverse on both sides. That space retains the
dimer location, the other trimers and the record. A return
must therefore restore the original layout at the same
marker with that same initial species, up to the stated
error. The dimer location uniquely specifies the replaced
trimer position. With a single marker the source norm is
at most $\sqrt2$ and the inverse stays bounded by a numerical
constant for sufficiently small $x$ at each fixed $L$.
There is no launch from the all-data sector.

Thus after division by $x^8$ the zero-mixing energy with
two or more markers is the scalar
$$
             \sum_j [\nu-2f(d_{j-1},d_j)] ,                       \tag{5}
$$
where $d_j$ are the lengths of the payloads. The factor two
counts the two recorded launches. Indeed each signed walk
gauges to the scalar walk by the parity of the bits crossed.
The $g$ corrections to (5) are $O_L(g)$ by the same gap.

## Strict length selection

The coordinate increments of $f$ are positive and in
either coordinate their successive ratios are at most
$1/16$. For example diagonalize the other path, at
spectral value $s$. Write $y=s+4\ge 6-\eta$ and
$p_0=0$, $p_{j+1}=(y-p_j)^{-1}$. For near cost
$a=\pm\eta$ the return at length $j$ is
$u_j=(y+a-p_j)^{-1}$. The $p_j$ are strictly increasing
and below $1/5$. Using
$u_{j+1}-u_j=u_{j+1}u_j(p_{j+1}-p_j)$ gives the ratio
$$
     \frac{u_{j+2}}{u_j} p_{j+2}p_{j+1}
       \ \le\ \frac{y+a}{y+a-1/5}\,\frac1{25}<\frac1{16}.
$$
Average against the other endpoint spectral measure.

The mixed increment is nonnegative. Number both paths from
their sources. Expand the inverse in powers of
$10I-(L_d\otimes I+I\otimes R_l)$ divided by 10, with
overall factor $1/10$. The matrix before division is
entrywise nonnegative and has row sums below 10. Increasing
either length adds vertices while preserving all old entries.
The mixed increment counts walks using both new boundaries.
Consequently pairing the lengths in the same sorted order
can only increase the sum of $f$, by successive uncrossings.

For clarity let $\Delta_j=F_{j+1}-F_j$ and let $A_{j,k},B_{j,k}$
denote the left and right increments at $(j,k)$.
For $j\ge1$,
$$
 16\Delta_j\le A_{j-1,j+1}+B_{j,j-1}
       \le 2\Delta_{j-1}+\Delta_j .
$$
For the second inequality use
$A_{j-1,j+1}\le A_{j-1,j}+B_{j,j}$ and
$\Delta_{j-1}=A_{j-1,j}+B_{j,j-1}$.
The increments therefore decrease strictly. Equation (4)
and $L=\sum_j(d_j+7)$ give
$$
 (5)+\kappa L\ \ge\ (\Delta_{n-1}-\Delta_n)\sum_j|d_j-n|.
$$
The bound is saturated at zero for uniform lengths. Zero
or one marker gives a surplus at least $\kappa L/2$ on
sufficiently long rings. This proves a strict gap at
$g=0$ above all translates of the uniform layouts.
It survives the small corrections on each fixed ring.
The eliminated components tend to zero by the positive
gaps. Thus the lowest $(n+7)2^{nJ}$ states converge as a
subspace to arbitrary bits on these layouts.

## The first data term

On one tape write $P$ for bit parity and
$\alpha_i=Z_{<i}X_i,\ \beta_i=Z_{<i}Y_i$, with zero-based
indices. The [two-species kernel proof](../two_rail_turn_20261219/EXACT.md)
applies with the scalar path diagonals adjusted separately.
At nonzero $g$ the left path gains $-4g$ at 0, the right
path $+g$ at $n$. Both keep their scalar hopping in the
prefix gauge, the same reads and the same $X,Y$ turns.
Indeed the species endpoint heat kernel is a scalar
independent of initial species plus a vector proportional
to its sign. This follows by the scalar-plus-Clifford-vector
Schur steps in the cited proof, which allow arbitrary scalar
diagonals. The record forces a sum over the two diagonal
species products. Single vectors cancel exactly.

Let $T_{ij}=\int_0^\infty l_i(u)r_j(u)\,du$. For $l_i,r_i$
the Laplace transforms are
$$
             G_{n0}G_{0i}G_{in},\qquad G=(s+H)^{-1}
$$
with $H=L_n,R_n$ at zero mixing, respectively. The first
vectors are $-2g^2 z_s$ times these profiles on $\alpha_i$
and $iP\alpha_j$, with $z_s=(-1)^s$, as in
[the ordered insertions](../two_rail_turn_20261219/README.md#the-first-nonscalar-term).
Thus after removing scalars, the first data term in (1)
is $x^8g^4$ times
$$
       -8\sum_{r,i,j} T_{ij}\alpha_{r,i}\otimes
                 iP_{r+1}\alpha_{r+1,j}
           +i\sum_{r,i<n-1}\beta_{r,i}\beta_{r,i+1} .              \tag{6}
$$
The factor $-8$ includes the negative return and the two
species. The heat integrals are analytic near zero mixing
by the positive gap and finite-dimensional perturbation
expansion. The scalar endpoint shifts give $O_L(g^5)$
error in the product. The outer error $O_L(x)$ is also
$o_L(g^4)$. No subtraction depending on payload bits
has been used.

## Full count

The two lists of transform numerators over their respective
cubed determinants, with $y=s+4$, $U_{-1}=0,U_0=1$,
$U_{j+1}=yU_j-U_{j-1}$, are
$$
          U_i(U_{n-i}+\eta U_{n-i-1}),\qquad
                  (U_i-\eta U_{i-1})U_{n-i}.
$$
These are the interchanged lists of the
[four-state congruence proof](../d4_range3_20261219/BAND.md#the-transfer-keeps-all-directions)
at parameter $-\eta$. To see the rank directly keep
$i=0,\ldots,n/2$ and replace the other rows by the differences
of row $i$ and row $n-i$ divided by $\eta$ for $1\le i<n/2$.
This common invertible transformation gives identical
difference numerators $U_{n-2i-1}$. The retained rows limit
to $U_i U_{n-i}$. Their first row and successive differences
have distinct even degrees $n,n-2,\ldots,0$. The other
rows have distinct odd degrees. The denominators coincide
at zero and have no imaginary-axis zeros. Convergence of
the rescaled transforms in the square-integrable time norm
follows from Parseval and the common integrable large-frequency
bound from the polynomial degrees. Thus the transformed
matrix tends to a positive definite Gram matrix. Its
symmetric part, and hence that of $T$, is positive definite
for sufficiently small $\eta>0$ at each fixed even $n$.

With [strings to the right](../two_rail_turn_20261219/README.md#leading-spectrum)
the product in (6) is a nearest-cell Majorana bilinear.
The beta block is an invertible skew path at even $n$.
Writing $S,A$ for the symmetric and skew parts of $T$,
the alpha symbol up to common sign and scale is
$S\sin k-iA\cos k$. Congruence by $S^{-1/2}$ reduces
the root condition to $\tan k$ an eigenvalue of
$iS^{-1/2} A S^{-1/2}$. At a root the transformed
derivative on the kernel is $1/\cos k$ times identity.
Hence each eigenvalue contributes two opposite crossings,
counting multiplicity. The infinite leading free theory
has $n$ Majoranas of each chirality and $c_L=c_R=n/2$.
The argument allows coincident momenta and gives no
microscopic fixed-coupling conformal limit.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
