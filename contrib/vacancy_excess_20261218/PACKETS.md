# Physical particle and hole estimates on a material window

**[proved]** Use a ring with an unrestricted choice of occupied
number, zero occupied-number chemical potential, unit hopping and
interaction $s\sum A_j h_{j,j+1}$ as in the [README](README.md).
The same nearest-neighbor internal matrix acts between consecutive
labels. We work at a minimum of the full labelled cover over occupied
numbers. Choose a minimizing eigensector of definite $N$, with
normalized vector $\Psi$. This number-changing argument uses that
minimum. The internal space is the full tensor product on the ordered
labels. No other charge is fixed. Write $V_N=\sum A_j h_{j,j+1}$.
For definiteness take $0<s\ll1,\ L\ge s^{-1}$. The elementary free
energy comparison gives $N/L\to1/2$ (the full cover kinetic minimum
is that of the periodic hard-core gas). The proof below is local in
the choice of a material label.

## Empty intervals have uniform tails

For all labels $j$,
$$
              \|1_{\{g_j\ge K\}}\Psi\|\le C^{K+1}/K! .        \tag{1}
$$
For the compression to $g_j\ge K$, insert $\lfloor(K-2)/2\rfloor$
extra particles in the first $K$ empty sites beyond particle $j$.
Leave a vacant margin and use one symmetric hopping ground orbital
on each disjoint pair of sites, with any fixed new internal labels.
This gives an isometric trial operation: delete the assigned new
labels to recover the old configuration. The number is changed by
the same amount on the whole compression. All hopping matrix elements
involving old particles except at the bounding particles are preserved.
Dropping those two particles' hopping terms on both sides costs
at most a constant. Each pair saves one unit of kinetic energy.
Hops between different pairs leave the subspace with one particle
per pair. Interactions outside the gap including the old labels
are unchanged except for the divided contact, so the additional cost
is at most $C s(K+1)$. By global minimality the compression has
energy at least $E+cK$ for sufficiently large $K$. The off-block
part across this projection has bounded norm and connects only
to $g_j=K-1$, since only the two adjacent particles change $g_j$.
Project the eigenvalue equation to get (1) by iteration. If the
compression is empty no argument is needed.

In particular, for any material interval $I$ the squared mean of
$\sum_{j\in I}(1+g_j)$ is bounded by $C|I|^2$, also with highly
correlated gaps. We mean the expectation of the square. Consequently
an event or bounded diagonal weight going to zero in mean remains
small in mean when multiplied by the normalized count of cuts with
rank in $I$. This follows by Cauchy–Schwarz.

## Test convention

Put the physical cut at $x$ and use physical fermions near that
cut. A fixed exterior label $a$ serves as the start of their order
as in [RANK](../tagged_vacancy_20261218/RANK.md). For an annihilation
or creation in a window of radius less than $N/20$, keep the left
exterior labels and continue the count in order on the right,
giving one fewer or one additional label. Choose $a$ about $N/3$
labels to the left of the test rank, and end the chart about
$N/3$ to the right. Only use rows whose cut ranks are within $N/10$
of the test rank. Thus the window and both neighboring hopping links
are strictly in the chart for every contributing configuration.
In a row of the target space let $P_j(x)$ project to rank $j$
at the cut, counting from that same left endpoint. An operation
at one site changes the cut rank by zero or one in absolute value.

To transport the internal tensor factors, delete the factor at the
test label for an annihilation and store it in a passive $d_{\rm mat}$-
dimensional register. For a creation insert a fixed unit vector at
that label. These are isometries, **the same for every term of the
packet**. Outside the test region the labels and internal factors
move together. For an operator $D_x(f)=a(f_x)$ or $a^\dagger(f_x)$
the local CAR and commutators are therefore those of the open
physical chain in this chart. In more detail, fix the two anchor
particles and list the occupations between them. Use the ordinary
exterior-algebra sign counted after the left anchor. Hops beyond
the window commute with the Fock insertion wherever they do not
move across its support, since they preserve that count on the
left of the insertion. Moving an anchor itself by one step passes
only an empty site, so the count and sign are unchanged. The cut
rank changes only at a hop across the cut. This also shows why a
choice of a fixed physical seam irrespective of the packet would
be inconvenient. All operator assertions with $D_x$ below are
restricted to the indicated rows. They can equivalently be defined
as zero beyond the larger chart with a buffer. Changing the exterior
anchor in the allowed range does not affect the charge norms.
Indeed it changes the count by a fixed integer and changes the
chart by relabelling. The passive register and common internal
isometry drop out of squared charge norms.

For any window $I$ of $m$ successive ranks in this chart set
$$
  \mathcal N_I(D)^2=\frac1m\sum_{x\in\mathbb Z_L}
                   \sum_{j\in I}\|P_j(x)D_x\Psi\|^2 .
$$
Translations are summed **in squared norm**. We have
$\mathcal N_I(D(f))\le C\|f\|_2$ by putting the enlarged rank
projection on the input, using the CAR bound, and counting the
possible cuts with (1). No factor $L/m$ occurs.

## A commutator estimate

Denote by $C_x(f)=V_{N\pm1}D_x(f)-D_x(f)V_N$ the interaction
commutator with the target number chosen appropriately. Suppose
$I$ is within $O(m)$ ranks of the insertion label. For a packet
of support radius at most $K m$ and $\|f\|_2\le1$,

$$
              \mathcal N_I(C(f))\le C_K m,\qquad
              \mathcal N_I(C(f))=o_K(m)\quad(m\to\infty).     \tag{2}
$$

The second statement uses $s\to0$ too, uniformly for each fixed
$K$. All rank and packet windows here are within the preceding
chart. The first estimate has $C_K\le C(1+K)$, by discarding
unchanged contacts and using the norm on the remaining interval
on both sides of the packet.

Here are details for the gain. Split the physical support into
consecutive groups $U$ of at most $a m+1$ sites for $0<a<1$.
Take first one group and denote its packet by $f_U$. Resolve the
input by the rank $r$ immediately before $U$, using the same
count on the output. The operation in $U$ does not change this
count. Only $O_K(m)$ ranks are possible in view of the selected
rows. For given $r$, the affected contacts fall into two classes.

* At most $C(|U|+1)$ contacts touching the group or the fixed
  insertion label cost $C(|U|+1)\|f_U\|_2$ in operator norm on
  this block, by expanding the two sides separately. We include
  the entire possible range of ranks in $U$ and its endpoints.
* Away from those contacts the physical occupations are unchanged.
  On the stretch between the insertion label and the group the
  offset between the assigned internal factors and the old ones
  is exactly one. Thus the remaining difference is the packet
  applied to a sum of the form
  $$
              \sum_{i\in I_r} A_i(h_{i+e,i+e+1}-h_{i,i+1}),
                  \qquad e=1\ \text{or}\ -1 .                \tag{3}
  $$
  Here $I_r$ is a subinterval of a deterministic $O_K(m)$
  neighborhood of the test rank. To verify (3), on the left of the
  group the physical rank enumeration is unchanged, and on the
  right it changes by the inserted number. The enumeration of
  **internal** factors changes by that number at the fixed label.
  Beyond both locations the changes agree. Where just one change
  has occurred, the old adjacent pair is coupled to the preceding
  or following internal pair. The common isometry transports these
  factors exactly. The term with $\alpha$ in place of $A_i$
  telescopes at a cost at most $2\|h\|$.

The maximum conditional norm of the centered version of (3),
divided by $m$, tends to zero in squared mean by
[AVERAGE](AVERAGE.md), using two prefixes for an interval and
the two possible signs. Both this bound and the group norm estimate
can be summed over $x$: for the centered term multiply its squared
conditional norm by the count of cuts in the enlarged rank window
of size $O(m)$ at the **original** cut. The input there is within
one rank of $I$ regardless of how far the group lies within the
packet. The normalized count has bounded second moment by (1),
and the normalized maximum conditional squared matrix element
relative to the input probability is bounded. This gives $o_K(m)$
in the averaged norm for each fixed group. More explicitly, the
operators in (3) and the preconditions on $r$ and cut rank are
diagonal in the charge coordinates. The packets in $U$ have
orthogonal output blocks for distinct $r$. Applying their norm
bound before summing the input preconditions gives exactly this
count estimate, without a factor from the number of possible $r$.
Summing the near-group bounds by
$\sum_U\|f_U\|_2\le C_K/\sqrt a$ gives
$C_K\sqrt a\,m+o_K(m)$ at fixed $a$. Then let $a\downarrow0$.

## A shell at physical energy $\delta$

Write $h_{\rm f}$ for the one-body hopping with symbol $-2\cos k$,
using $dk/(2\pi)$. Test by a smooth normalized-size packet in
$c\delta\le h_{\rm f}\le C\delta$ for annihilation or
$c\delta\le-h_{\rm f}\le C\delta$ for creation,
$0<\delta\le 2$. It suffices to consider a Fourier support of
length at most $C\delta$ and
$$
      \|\partial_k^j\widehat f\|_\infty
                         \le \delta^{-1/2-j},\quad 0\le j\le12. \tag{4}
$$
Fixed multiples are allowed by linearity. Use the infinite-line
Fourier transform and truncate the physical packet to
$|u|\le\lfloor N/30\rfloor$ in the chart. Put $m=\lceil A/\delta\rceil$
for a sufficiently large **fixed** constant $A$.

For $\delta\ge c_0\sqrt{s}$, with any fixed $c_0>0$,

$$
 \sup_{|I|=m}\mathcal N_I(D(f))
               \le C s/\delta^2+ C(N\delta)^{-8}/\delta ,
 \qquad
 \sup_{|I|=m}\mathcal N_I(D(f))=o(1)
       \quad\text{if }\delta\asymp\sqrt{s}.                   \tag{5}
$$

To prove this, use $f_u=e^{-u h_{\rm f}} f$ on the positive shell
or $e^{u h_{\rm f}}f$ on the negative one for $u\ge0$. In the
packet class (4) its norm is at most $C e^{-c\delta u/2}$,
by the product rule. Truncating a hopping commutator at the chart
edge costs at most $C(N\delta)^{-8} e^{-c\delta u/2}$ in packet
norm, by Fourier integration by parts. The tails beyond $K m$
have norm at most $C(1+K)^{-10}$ in the original packet after
using the same Fourier bound. Thus (2) applies also to these
packets, by summing dyadic physical tails with the linear growth
of $C_K$. Its little-oh estimate is uniform after removing the
exponential factor.

Let $P_w(x)=\sum w(j)P_j(x)$ be one on $I$, tapered to zero
over $m$ ranks at either side with slopes at most $1/m$.
With $H'$ the target Hamiltonian tensored with the identity on
any passive register, consider

$$
             e^{-u(H'-E)} P_w(x)D_x(f_u)\Psi .
$$

The semigroup is contractive by the choice of occupied sector.
At infinity the vector vanishes. Differentiate and integrate
from zero. The free commutator on the packet cancels the derivative
of $f_u$. The remaining terms are the truncated tail error,
$sP_w C_x(f_u)$ and $[H'_0,P_w]D_x(f_u)$. The last operator
commutator is supported at the cut, has norm at most $2/m$,
and needs only the input ranks in the taper enlarged by one.
Interactions commute with $P_w$.

Take the square-summed norm in $x$ divided by $\sqrt m$ and use
the triangle inequality under the integral. Write $M_\delta$ for
the supremum on the left of (5) over all test ranks and packets
of class (4). Covering the enlarged taper by a bounded number
of windows gives
$$
 M_\delta\le \frac{C}{m\delta}M_\delta
           + C\frac{s m}{\delta}
           + C\frac{(N\delta)^{-8}}{\delta}.                 \tag{6}
$$
The first constant is independent of $A$. The use of the same
supremum is legitimate since charge-only squared norms do not
depend on where the passive internal factor is stored. Choose
$A$ once to absorb this term. At $\delta\asymp\sqrt{s}$
the middle term on the right improves to $o(sm/\delta)$ by
(2). Since $N\ge c/s$, the last term vanishes there. This proves
(5), including its uniform little-oh conclusion.

For any fixed $0<c_1<c_2<\infty$ the little-oh estimate holds
over $c_1\sqrt s\le\delta\le c_2\sqrt s$. This uses the local
contact theorem only on a sequence of blocks of diverging size.
No rate for that theorem has been assumed.
