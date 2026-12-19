# Spacing and mode count of the four-state three-site chain

Use the [physical reduction](REDUCTION.md). Let $H_d(a,b)$
be the path on $0,\ldots,d$ with diagonal 4, extra costs $a,b$
at 0 and $d$ and hopping $-1$. Both costs apply for $d=0$.
At zero mixing put
$$
 L_d=H_d(\eta,0),\quad R_l=H_l(0,-\eta),\quad
 f(d,l)=\langle d,0|(L_d\otimes I+I\otimes R_l)^{-1}|d,0\rangle,
 \qquad F_d=f(d,d).
$$
The matrix of squared source amplitudes, with rows and columns
indexed by the species A and B, is
$$
           W=\begin{pmatrix}1&9/8\\9/8&1\end{pmatrix}.
$$
Its sum is $S=17/4$. For $n$ even, $n\ge2$, take the marker
price
$$
  \kappa=\tfrac S2 (F_{n+1}-F_{n-1}),\qquad
                   \nu=S F_n-(n+6)\kappa .                       \tag{1}
$$

## The asymmetric endpoints still select the length

Fix $0<\eta\le1/16$. We give details because a *negative*
termination on the right can invalidate a monotonicity argument
based on the short-time heat kernel alone.

The two endpoint resolvents at spectral shift $s$ use the map
$u\mapsto (x-u)^{-1}$, $x=s+4$. Starting at $1/(x+\eta)$
or $1/(x-\eta)$, iterate $d$ times for the left or right
path of length $d+1$. For $s$ in the spectrum of the other
path one has $6-\eta\le x\le10+\eta$. Both sequences increase
strictly. In the negative-termination case the first difference
has the sign of $1/(x-\eta)-\eta>0$. In the positive case
the sign is that of $1/(x+\eta)+\eta>0$. All entries are
at most $1/5$, so the ratio of successive increments is at
most $1/25$ by the recurrence. Averaging against the other
endpoint spectral measure proves both inequalities for
differences of $f$ with the opposite length fixed.

In fact the right increment at fixed $l$ is increasing in
the left length. To see this, write $y=5-s$, so $x=9-y$.
For the right scalar recursion $p_j$ the first difference is
$$
    p_1-p_0=p_1 p_0(p_0-\eta),\qquad p_0=1/(9-y-\eta).
$$
All its Taylor coefficients at $y=0$ are nonnegative, including
the constant since $1/(9-\eta)>\eta$. The same holds for the
individual resolvents by the recursion, and for each further
difference by multiplication by $p_{j+1}p_j$. The expansions
converge on $|y|\le3$ since the poles come from positive
path matrices at $s<0$. Evaluate the difference on
$5I-L_d$. Its entries are nonnegative before applying the
series, its norm is at most 3, and on extending the path at
the far end every old entry is preserved or increased in
coordinates counted from the source. All nonnegative powers
have that same comparison. This proves
$$
             f(d+1,l+1)-f(d+1,l)\ge f(d,l+1)-f(d,l).
$$
Uncrossing any inverted pair of lengths therefore gives
$\sum_j f(d_{j-1},d_j)\le\sum_j F_{d_j}$.

Write $\Delta_d=F_{d+1}-F_d$. With
$A_{d,l}=f(d+1,l)-f(d,l)$ and $B_{d,l}=f(d,l+1)-f(d,l)$,
the increment-ratio bounds give for $d\ge1$
$$
  25\Delta_d\le A_{d-1,d+1}+B_{d,d-1}
       \le 2\Delta_{d-1}+\Delta_d .
$$
Indeed $A_{d-1,d+1}\le A_{d-1,d}+B_{d,d}$ by positivity
of $B_{d-1,d}$, and $B_{d,d-1}\le\Delta_{d-1}$.
Thus the positive increments decrease strictly. For two or
more markers, $L=\sum(d_j+6)$ gives
$$
 \sum_j[\nu-S f(d_{j-1},d_j)]+\kappa L
      \ge \tfrac S2(\Delta_{n-1}-\Delta_n)\sum_j|d_j-n| .         \tag{2}
$$
With zero or one marker there is at most a bounded total
negative return, so the surplus is at least $\kappa L/2$
for sufficiently large $L$.

At nonzero small $g$ the correction per two-tape junction is
$O(g^2)$ uniformly in lengths, by the gap and the vanishing
of one switch between matched species. There are at most four
possible switches per head pair at any step. The compressed
beta exchange is bounded by $g^4$ per internal edge. To
compare with the uniform chain at fixed $g$, discard all
incorrect cells and, if needed, enough correct ones to
keep at most $L/(n+6)$ cells. There are at most
$C_n\sum|d_j-n|$ discarded sites since the change in cell
count is at most $\sum|d_j-n|/(n+6)$. Keep the unmodified
paths of correct junctions and concatenate them, adding
enough correct cells to complete the uniform ring. Removing
and adding the correction terms costs at most
$C_n g^2\sum|d_j-n|$ in energy by the norm bounds, just as
in the [five-state estimate](../d5_range3_20261219/SPACING.md).
The one- and zero-marker comparison needs only $C+C g^2L$.
Hence for fixed $n,\eta$ and sufficiently small $g$ the
minimum of the order-$t^4$ operator is still on the uniform
layouts, independently of sufficiently large compatible length.

## The transfer keeps all directions

In the [recorded two-species return](../two_rail_turn_20261219/README.md)
the two single-tape heat kernels are scalar plus a vector
proportional to the terminal species sign $z_A=1,z_B=-1$.
The proof in [EXACT.md](../two_rail_turn_20261219/EXACT.md)
works separately for arbitrary scalar endpoint costs, in
particular $L_n$ on the left and $R_n$ on the right. Both
marginals of $W$ are constant, so each single vector cancels
to **all orders** in the weighted sum. The cross product has
weight $\sum_{st} W_{st} z_s z_t=-1/4$. Thus in (3) of the
physical reduction the data terms are exactly quadratic on
the uniform layouts. Their first nonconstant term, after
dividing by $g^4$, is
$$
   \sum_{r,i,j}T_{ij}\alpha_{r,i}\otimes iP_{r+1}\alpha_{r+1,j}
       + i\sum_{r,i<n-1}\beta_{r,i}\beta_{r,i+1}.
$$
Here $\alpha_i=Z_{<i}X_i$, $\beta_i=Z_{<i}Y_i$, $P$ is
tape parity, and $T_{ij}=\int_0^\infty l_i(u)r_j(u)\,du$.
The left and right profiles have Laplace transform
$G_{n0}G_{0i}G_{in}$, with $G=(s+L_n)^{-1}$ or $(s+R_n)^{-1}$
as appropriate. This sign and normalization use the negative
return, two possible orders per leg and the weight $-1/4$.
Both legs have analytic expansions with even powers only.
The exact transfer after division by $g^4$ is $T+O_n(g^2)$.

The symmetric part of $T$ is positive definite for all
sufficiently small positive $\eta$ at each fixed even $n$.
Here a perturbation argument directly at $\eta=0$ would
encounter a deficient rank. Instead set $x=s+4$ and let
$U_{-1}=0,U_0=1,U_{i+1}=xU_i-U_{i-1}$. The two transform
numerators over the respective path determinants cubed are
$$
      (U_i+\eta U_{i-1})U_{n-i},\qquad
                U_i(U_{n-i}-\eta U_{n-i-1}) .
$$
On **both** lists keep rows $i=0,\ldots,n/2$ and form the
additional differences of rows $i$ and $n-i$ divided by $\eta$
for $1\le i<n/2$. This is an invertible common row operation,
thus a congruence on $T$. The difference numerators are
identical on the two sides,
$$
              U_{i-1} U_{n-i}-U_i U_{n-i-1}=-U_{n-2i-1}.
$$
The retained numerators limit to $U_i U_{n-i}$, whose consecutive
differences and initial row have degrees $n,n-2,\ldots,0$.
The extra rows have distinct odd degrees $n-3,n-5,\ldots,1$.
The two limiting lists are therefore identical and independent.
Their transform denominators also coincide in the limit.
These are limits in the square-integrable time norm by
Parseval, since the shifted path determinants on the imaginary
axis stay uniformly away from zero on compact sets and their
degrees give an integrable tail for each product. The congruent
transfer limits to a positive definite Gram matrix. This
proves the assertion by continuity.

The [right-to-left parity strings](../two_rail_turn_20261219/README.md#leading-spectrum)
make the first term a nearest-cell Majorana bilinear. The
beta path is invertible at even $n$. If the real transfer
has symmetric part $S_*>0$ and skew part $A_*$, the alpha
Bloch matrix up to sign and scale is $S_*\sin k-iA_*\cos k$.
Congruence by $S_*^{-1/2}$ gives one root in each half
circle per eigenvalue of $iS_*^{-1/2}A_* S_*^{-1/2}$, with
opposite definite slopes on the two kernels, counting multiplicity.
One may take the two half circles separated at $\cos k=0$.
The count is $n$ real modes of each chirality, hence free
$c_L=c_R=n/2$. This holds also for the exact coefficient at
sufficiently small fixed $g$ by positivity of its symmetric
part. No resonance exclusion is used.

## Explicit verification

[certify.py](certify.py) uses rational two-path inverses for (1)
and interval arithmetic for the symmetric-part test.
For the transfer take $G=(L_n\otimes I+I\otimes R_n)^{-1}$
and $v=|n,0\rangle$. Denote by $P_{L,i},P_{R,j}$ the coordinate
projections in the two paths. Sum
$$
     v^t G P_1 G P_2 G P_3 G P_4 G v
$$
over the six interleavings of the ordered lists
$(P_{L,0},P_{L,i})$ and $(P_{R,n},P_{R,j})$. At fixed heat
time those interleavings partition the product of the two
ordered simplices for $l_i$ and $r_j$. Integrating the five
successive heat durations gives precisely these five resolvents.
The computation needs a single ordering on each leg, with
the other factors already accounted for in the normalization.
The script starts from an exact inverse, encloses the sums
and real symmetric elimination at 1,024 bits, and requires
all pivots strictly positive. It verifies $\eta=2^{-3n-2}$
for even $2\le n\le16$. The all-size proof gives no formula
for the cutoff in $\eta$.

Codex (GPT-6), 2026-12-19. Analytic proof and
[computer-assisted examples](certificates.txt). No independent
review.
