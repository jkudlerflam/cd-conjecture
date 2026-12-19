# Fixed-coupling order with polynomial scales on qutrits

## Result

**[Proved]** Use the [three-state, three-site Hamiltonian](README.md)
with $a=2+n^{-2}$, $b=n+5$ and price (1), including its half-slack
window with the corresponding adjusted $r$. There is a fixed
polynomial $P$ with the following property. Put
$M=(n+1)(1+|\log t|)$. For $tP(M)$ sufficiently small, keep all
couplings fixed as $L$ grows. Let $E_L$ be the unrestricted
ground energy, $e$ its thermodynamic density and $\omega=t^2/n^3$.
For all $L$ above a polynomial in $M$,
$$
 |e+r t^2|\le\omega tP(M),\qquad
 \begin{cases}
 |E_L-eL|\le\omega tP(M)& b\mid L,\\
 E_L-eL\ge c\omega & b\nmid L
 \end{cases}
$$
for an absolute $c>0$. In a translation-invariant ground state
on a compatible ring the law of the C indicators at any $k$
prescribed sites differs in total variation by at most $ktP(M)$
from one uniformly shifted periodic word $110^{n+3}$. Thus
translation-invariant limits have a physical Bragg atom at
$2\pi/b$ within $2tP(M)$ of $4\cos^2(\pi/b)/b^2$.
Choose $t$ small enough for a positive lower bound there.

In particular an inverse-polynomial $t$ in $n+1$, with sufficiently
large fixed exponent and small prefactor, suffices even for this
last requirement. The coefficient hierarchy for **marker order**
can therefore be polynomial in the payload length. We do not
obtain a thermodynamic separation of all payload levels, or
determine their criticality. The same order proof applies at
fixed $n$ with $a=3$ allowing constants depending on $n$.

## Local rotation

We verify the [local cost criterion](../small_marker_order_20261219/ORDER.md).
Polynomial bounds below, written $P(M)$, may increase between uses.
Set $u_i=1$ on a singleton C with two data neighbours and zero
otherwise. The count identity $h=\sum u_i-N_{CCC}$ holds on
every configuration. Absorb $-aN_{CCC}$ into the large diagonal
penalty, leaving at least $t^{-2}Q/2$.

Write $J_0$ for the walk with both spectator sites data and $J_2$
for its part with both C. The former always moves one singleton,
with at most two incident edges per singleton. In particular
$K=a\sum u_i+J_0$ has a local diagonal dominance margin $1/n^2$
per singleton. The latter has at least one endpoint with a
nearby $Q$ violation, since it sends $CCdC$ to $CdCC$. An endpoint
without such a violation has a singleton nearby.

For a potential source $i$ at the last C of a dimer use
$A_i$ for the directed injection from $CC10d$ to $CC1Cd$
with $d$ a bit. On locally neutral words, these are exactly
the actions of $V$ that remain free of $Q$ violations.
For a cutoff $R\ge n+2$ put
$$
 Y_i=\frac1a\sum_{p=0}^R(-J_{\rm head}/a)^p A_i,\qquad
 S_i=Y_i-Y_i^\dagger .
$$
Here $J_{\rm head}$ follows just the new C with the two-data
spectator walk. Define this as a sum over left/right paths from
the insertion. A blocked step gives zero. This prescription is
local even away from neutrality. Each path is a signed partial
permutation because the insertion and the specified successive
steps are individually injective. All of them preserve **every**
triple violation indicator in $Q$ and every CC bond, since only
a bit with two adjacent bits is replaced by C, then the singleton
moves with data on both exterior sites. Each $Y_i$ has absolute
row and column sums bounded by $(a-2)^{-1}=n^2$. Set
$q=2/a<1$ and take $R$ polynomial in $M$ with $q^R\le t$,
possible since $-\log q\ge c/n^2$.

Use the [symmetric product](../small_marker_order_20261219/ROTATIONS.md)
with generators $tS_i$, sign chosen for the commutator
$[t\sum S_i,H]$. The penalty and dimer price are exactly
unchanged. In the other terms keep the first two Taylor orders,
with the exact remaining local matrices of absolute norm
$\le t^3 P(M)$ per center. The cone radii and counts of local
operations are polynomial in $M$. All classifications below
use buffers larger than these cones, so local neutral identities
can be verified on long completed words. Completion just keeps
whole dimers and their opposite guards and pads by data.

### Clean entries

Write $S=\sum S_i$ and temporarily discard terms reaching a
$Q$ violation on either side. This classification commutes
with the rotation when made by the individual violation tests.
In the expansion of $K+tV$, the order-$t$ action out of a
neutral input is
$$
          V+[S,K]\quad\leadsto\quad \sum_i(A_i-KY_i).
$$
On a reached path $K=a+J_{\rm head}$ and the geometric remainder
has absolute norm at most $q^{R+1}$ per source. There is no
neutral-to-neutral action here. The order-$t^2$ neutral compression
of $[S,V]+[S,[S,K]]/2$ is the sum over markers of
$$
          -Y_i^\dagger A_i-A_i^\dagger Y_i+Y_i^\dagger K Y_i.
$$
Only one path and its own unique reversal contribute by the
[guard and return calculation](README.md). This expression differs
from $-A_i^\dagger Y_i$ by at most $n^2 q^{R+1}$. To count the
spacing diagonal mark every literal $0CC1$ on any word.
These marks never overlap. Between marks let $j$ be the number
of unmarked sites, and $m=\min(j,R+1)$, taking $m=R+1$ if
there is no further mark in range. In a neutral region the first
unmarked site, if present, is the possible injection bit. Put
$\chi=1$ when $m>0$ and this site is 0, and set it to zero
otherwise. Walks through $R$ steps see the same right limit
for lengths $j$ and $m$. Thus the neutral diagonal may use
$-\chi G_m$ per mark up to $P(M)t$ in this second coefficient.
This computation includes the case of no marker in the buffer,
when there is no injection.

### Spacing and local payments

Add $r t^2$ per site and use the following nonnegative diagonal
extension in units of $t^2$. Each mark carries the cost
$$
             \nu+(4+m)r-\chi G_m
$$
with $r$ on every unmarked site beyond the
first $R+1$ in its gap, also on every site when there is no mark.
Use a test $d_i$ at the beginning of each mark when $m\ne n+1$
or $\chi=0$, and at each extra site receiving $r$. The spacing
inequality and the explicit increments in the price calculation
give at least $c n^{-3}$ per failed test for all $n$. The
extension vanishes elsewhere. These tests combined with
$Q,u_i$ give the prescribed cells in the interior of every
long zero-test interval. Indeed a gap that is too long either
has an extra site or is detected at its beginning. Trim
$O(R+n)$ sites at both ends to locate complete neighbouring
marks and all their unconstrained payloads.

Here are the remaining costs in physical units. They verify
both the signed lower bound and the entrywise absolute form
bound of the criterion. Apply the elementary payment
$2|x^*B y|\le D\|x\|^2+\|B\|^2\|y\|^2/D$ also to matrices
of absolute values, using their row and column bounds. Register
contributions by the changed site and use enlarged common
windows for the endpoint tests, as in [the local bookkeeping](../small_marker_order_20261219/COSTS.md).
Only polynomially many centers or payments meet any site.

* For $J_2$ before rotation use $D=t^{-2}/P(M)$ on a violating
  endpoint. The other end either also violates a test in $Q$
  or has a singleton, so its $P(M)t^2$ payment uses a vanishing
  part of the available margins. Every correction to $J_2$,
  as well as the source entries incident to a violation,
  has at least one such endpoint and size $\le tP(M)$.
  There the second payment is at most $t^4P(M)$ without any
  condition at that end.
* Entries of $K$ already have the stated singleton payments.
  Corrections of size $tP(M)$ between two singleton-containing
  buffers use a vanishing part of the remaining $n^{-2}$ margins.
  Between a clean neutral end and an end with a singleton,
  the computed residual is at most $P(M)(t q^R+t^2)$.
  With $D=1/P(M)$ sufficiently small on the singleton side
  the other payment is at most $t^4P(M)$.
* The neutral compression errors, including the geometric
  cutoff, are bounded by $t^3P(M)$ locally. Extending the
  spacing diagonal away from neutrality costs at most
  $t^2P(M)$ at a nearby singleton or high violation. The
  redistribution of $r$ from unmarked sites is a literal
  diagonal reassignment independent of those defects.

In each case one retains a positive local term consisting of the
off-diagonal matrix with its payments, debiting those payments
from the indicated diagonal margins. The remaining diagonal
balances and small errors are kept separately. The same
estimates on the absolute forms bound each local matrix by
the nearby costs plus $t^3P(M)$. Thus in units $\omega$ the
criterion applies with local costs proportional to
$$
 \omega^{-1}\left(t^{-2}Q_i+n^{-2}u_i+\omega d_i\right)
$$
and error $tP(M)$, where $Q_i$ tests one triple. The only
terms with large coefficients in this statement are funded
by the matching large costs. They never require a radius
or error constant polynomial in $1/t$.

## Uniformity and physical order

To allow $b$ to vary, increase the complexity parameter in
[the local criterion](../small_marker_order_20261219/ORDER.md)
to a polynomial in $M$ including $b$. In its open cut argument
the pair of observed phases has probability at least
$1/(2b^2)$ for small error, so conditioning adds a polynomial
factor. The phase separation is $1/(2b)$, and the Hamming
ramps may take $\delta=1/(400b)$, again costing polynomial
factors. The dyadic losses use convergent numerical sums after
these factors are extracted, and the base interval can be
polynomially enlarged. The final common-phase conditioning
costs at most another factor $2b$. These are all uses of a
fixed period in the bounds. The defect price in the base step
is an absolute constant in the chosen units and loses at most
a fixed fraction in the iteration.

This gives the surface statement and a common marker phase
in the rotated state. On undoing the circuit a projector on
any $k$ specified indicator positions changes in operator norm
by at most $ktP(M)$ by telescoping over the union of the cones.
For a translation-invariant physical state average the test
over its translates, making the common phase uniform. Applying
the two-site estimate in the mean squared normalized Fourier
sum proves the atom statement as in [the four-state calculation](../small_marker_order_20261219/README.md).
This is an analytic extension by Codex (GPT-6), no independent
review.

Run `python3 rotate.py` in this folder with NumPy (under one
second). [The self-check](rotate.py) tests 234 local commutations
and 3,810 truncated rotations on signed paths of one to seven
positions at both masses, with the walks built from the
literal matrix. This checks local ingredients of the proof.

The [momentum theorem](../marker_exponential_20261219/SMALL.md)
also gives exponentially close copies of a low spectral window,
with polynomial bounds on the inverse exponent.
