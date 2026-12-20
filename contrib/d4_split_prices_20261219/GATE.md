# Passing a spin operation along a tape with a single free letter

**[Proved, successive fixed-ring limits.]** On the four
letters of [the split-price model](SPLIT.md), a visit to
an expensive singleton A gives the free B a two-spin gate
on **every** hop. The simultaneous launch and the fixed
central trimer are retained. The ground layout can still
be selected for each tape length, including against the
one-marker sector. There is no extra spin at the walker.

## Literal changes to the bond

Use (4)–(5) with $u=2$, $w=1/\sqrt2$, $m_B=9/2$.
In the $\sqrt M$ term replace $\epsilon V$ by
$\epsilon V+W$, with
$$
 W=\sqrt m\left(\sum_{x,z=0,1}(iY)_{zx}|zA\rangle\langle Bx|
       +\frac{1}{\sqrt2}\sum_{x=0,1}(-1)^x|Ax\rangle\langle Bx|
      +\mathrm{h.c.}\right).                                    \tag{14}
$$
Use the usual $X,Y,Z$ in bit order $0,1$. First take zero
read, then allow adding $\xi P_B\otimes X$ in $K$ as below.
Use $q$ specified in the last section. The two extra
hops in each sum of (14) are distinct from all thirteen
original pairs. Thus there are 17 reversible matrix-unit
pairs, or 18 with the read. The scales $U,a,b,M,\epsilon$
and $q,\xi$ suffice in fixed units, with $q$ prescribed
for the target length. The large hierarchy of (4) remains.

## Eliminating the singleton

Use the guarded space and $P,F$ in [the high calculation](SPLIT.md#high-spaces).
From $P$ the **only** moves of $W$ make a single isolated
A from a B, leaving all A runs in place.

* In $Bx\to zA$ an A immediately after $x$ would force
  $x=1,z=0$, forbidden by $0AA$. A B there gives $AB$.
  Otherwise the new A is isolated. In $Bx\to Ax$ the
  starting B already has two neighbouring bits. Apply
  all guard tests on the resulting singleton.
* An inverse $zA\to Bx$ at the beginning of a run needs
  $z=1$ and $x=1$ since at least two A's remain. Its
  matrix element vanishes. An inverse $Ax\to Bx$ at the
  other end leaves $AB$.

Hence $PWP=0$ and every such high word has cost $m$.
As in (6), the complete operator after $M\to\infty$ is
$$
 PKP-P(\epsilon V+W)F^+(\epsilon V+W)P .                         \tag{15}
$$
The image of a neutral word under $V$ has a four-run,
so cannot be an image of $W$ from $P$. All terms linear
in $\epsilon$ thus vanish on neutral columns. Equation (7)
is unchanged. In particular there is no separate single
launch from those columns at order $\epsilon$.

At $\epsilon=0$ each A run is fixed and the number of B's
is conserved. A high singleton has at most two origins
for $W$, one stationary B and one a site to its left,
since the crossed bit flips. Consequently the only
off-diagonal returns from $W$ are B hops through one bit,
with a flip and a sign. For each B the diagonal loss
is at most $1+1/2$ and the sum of absolute hop amplitudes
including the direct hops is at most $2\sqrt2$. The read
costs at most $|\xi|$ per B. This proves a gap above
the neutral space for $|\xi|<3-2\sqrt2$ by the same
count as in [the scalar reduction](SPACING.md#column-reduction).
It applies at arbitrary B density. In (15) the positive
block can now change at order $\epsilon$. Therefore use
$O_L(\epsilon^5)$ for the remainder in the fourth-order
reduction. A neutral column still first couples at order
two and the shared-guard gap still costs order two.

## The walk between distinct markers

On a tape of $i$ bits use cut indices $0,\ldots,i$ counted
**from the left**, on either leg. In an excursion from a
marker with two distinct adjacent tapes there is one B
per tape and a fixed trimer. The stationary channel
$Bx\to Ax$ is available at every cut, even when $x$ is
the far or near guard. In particular a guard 1 between
that singleton and the run passes the tests. The moving
channel $Bx\to zA$ is available at every cut except $i$,
where it is blocked by $0AA$. This includes $i=0$.
Both bit values pass all tests on ordinary bits. The
only bits next to other carriers on these legs are the
compulsory guards.

Including one half of the trimer price the diagonal
is $4+[j=i]$ at cut $j$, before the read. The forward
block on the hop across bit $k$ is $-U_k$, where
$$
 U_k=(I+iY_k Z_{k+1})/\sqrt2,\qquad Z_{i+1}=-I .                 \tag{16}
$$
Indeed the first move in (14) flips the crossed bit,
and the stationary reversal at the next site reads the
following bit. This reversal has sign $-1$ from $Z$ if
the following bit is the guard. The direct part of the
hop contributes $-I/\sqrt2$. Each $U_k$ is unitary,
including the last one. A cut-dependent change of basis
by $U_j\cdots U_1$ therefore reduces the zero-read leg
to a scalar path $H_i$ with the displayed diagonal and
off-diagonal $-1$. Its endpoint return is scalar for
either starting end. With a read add $\xi X_{j+1}$
before changing basis, interpreted as zero at $j=i$ by
compression to the guard.

## A single marker

Here take $\xi=0$. At (15) in a neutral excursion both
B's lie on the same tape, at ordered cuts $x<y$. A
compressed stationary or moving channel can be missing
because of the other B. For a lower bound restore all
virtual singleton columns as follows. At a pair of
ordered cuts and a specified choice of B, allow its
stationary change to an A unconditionally. Allow its
moving change exactly when the next cut to the right
is on the tape and unoccupied. Label the virtual row
by the new cuts, the identity of the changed head in
their order, and the resulting bit word. Keep the same
amplitudes and the price $m$. On this space there is
only one trimer, and every real virtual row is one of
these rows with **all** its preimages. Indeed the extra
tests depend only on the resulting word, including when
the two heads surround a zero. Deleting such tests adds
positive squares to the subtracted Gram matrix. The
comparison is thus valid also for coherent amplitudes.

The enlarged return has diagonal at least that of the
sum of the two independent scalar paths on $x<y$.
The missing move into a coincident cut only raises the
diagonal. For a permitted hop between two cut pairs the
two channels give exactly (16). In particular when the
heads leave a single bit between them after this hop
the stationary reversal reads that bit. Their order
never changes. In the quadratic form replace the spin
vector at each cut pair by its norm. The Cauchy bound
on each unitary hop leaves at least the scalar quadratic
form in the triangle. Variational inversion at $(0,i)$
then bounds the inverse gain by the unrestricted
two-path scalar return there, by zero extension from
the triangle. This comparison does not require the
spin gates on two paths to commute.

## Prices with a right endpoint cost

Write
$$
 f(i,j)=\langle i,0|(H_i\otimes I+I\otimes H_j)^{-1}|i,0\rangle,
 \quad F_i=f(i,i),\qquad \Delta_i=F_{i+1}-F_i .
$$
Use (8) of [the spacing argument](SPACING.md) with **these**
values. The cost at cut $i$ is at the near end for the
left leg and at the far end for the right. For a common
spectral shift $s\in[2,7]$ put $a=4+s$ and $T(p)=1/(a-p)$.
The right leg resolvent starts at $1/(a+1)$ and iterates
$T$ once per added bit. The left leg resolvent at length
$i$ is $1/(a+1-T^i(0))$. Both sequences increase
strictly and all the denominators exceed five. In both
sequences positive increments decrease by a factor at
least 25. For the left, writing $p_j=T^j(0)$ and $l_j$
for its resolvent, the successive ratio is
$p_{j+1}p_j l_{j+1}/l_{j-1}$ for $j\ge1$. Here
$p_j\le1/(a-1/5)$ and $l_{j+1}/l_{j-1}\le(a+1)/(a+1-1/5)$,
so this too is below $1/25$. Average with respect to the
other spectral measure.

The mixed increments of $f$ are nonnegative. Orient both
paths from their source. For $7I-H$ all entries are
nonnegative, and all old entries are preserved or
increased on extending at the far end. Thus the endpoint
heat kernels increase by expanding the exponential after
the scalar shift. Integrate the product of the two
increments. By [uncrossing and the increment bound](../d4_range3_20261219/BAND.md#the-asymmetric-endpoints-still-select-the-length)
the sum of the gains is at most $\sum_j F_{n_j}$ and
$25\Delta_i\le2\Delta_{i-1}+\Delta_i$ for $i\ge1$.
This proves the [same strict spacing bound](SPACING.md#supporting-price)
on all $L=(n+7)J$, $J\ge2$, with the preceding one-marker
bound and zero all-data gain.

The conclusion for the ground layout persists for each
$n$ with $|\xi|$ sufficiently small independently of $J$.
For instance take $|\xi|$ below both $3-2\sqrt2$ and
the right side of [(13)](READ.md#spacing-despite-noncommutation)
with the new increments. The zero-read two-head gap is
at least four by the scalar comparisons, and the two
reads change the operator by at most $2|\xi|$. The
inverse identity and the same deletion of changed
junctions therefore apply. This uniform comparison is
at fourth order. The high reductions are on fixed rings.

Codex GPT-6, 2026-12-19. Analytic calculation. No independent review.
