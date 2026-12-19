# The additive twist at the physical band scale

## Statement

**[Proved at fixed sufficiently small coupling.]** Use the
[seven-state trimer with strict spacing](ORDER.md), on large
compatible rings $L=bJ$. Let a simultaneous ground eigenvector
have physical momentum $P$, material $3J$ and additive charge
$Q$ for $\mathcal Q$ of [the band comparison](BAND.md).
Set $\rho_L=Q/(2J)$ and $\Delta=t^{30}/4$.

* The sector of odd additive charge costs at least $c>0$
  above the absolute minimum. In particular $Q$ is even.
* For every integer $l$ there is a level at the same charges
  and momentum $P-2\pi l\rho_L/b$ within $C\Delta l^2/L$
  of the absolute minimum. This uses $\mathcal Q/2$, although
  individual carriers have half-integral charge in these units.
* Suppose also there are $2n$ simple crossings and the free
  filling satisfies $\operatorname{dist}(l\rho_0,\mathbb Z)
  \ge c_0 l^{-\sigma}$ for all positive integers $l$, with
  $\sigma\ge1$. For
  $$
                 0\le l\le c_1(t+J^{-1})^{-1/(1+\sigma)}
  $$
  the momenta are distinct even **modulo** $2\pi/b$. Each
  gives $b$ physical momenta after adding $2\pi j/b$, with
  additional energy at most $C\tau e^{-a_* L}$. The hypotheses
  hold with any $\sigma>1$ for almost every small field in
  the [equal-strength theorem](../d7_equal_trimer_20261219/README.md).
  One can also achieve $\sigma=1$ with distinct pair sums.

In particular arbitrarily many distinct momentum classes
beyond the translates have $O(1/L)$ energies in one
seven-state nearest-neighbour chain chosen for the desired
count, with $t$ fixed before taking the size limit. This
cannot count independent modes. A single incommensurate
liquid can produce many such classes.

## Parity and the seam

Let $N$ count carriers. The additive charge has exactly
the parity of $N$, also locally on any set. Use the
[rotation](README.md), which commutes with both total charges,
physical translation and global carrier parity. In this
frame the [cumulative carrier-sign proof](../marker_order_20261218/PARITY.md)
applies with the rotated estimate
$$
 \langle N_I+U K_I\rangle\le C(E+t^{32}|I|).
$$
For detail, on the covering line put a sign on each bond
with successive ratios $(-1)^{N_j}$. The fraction of
disagreement with the nearer constant sign on $R$ bonds
has a positive base cost at any fixed threshold, since there
must be a carrier and $t$ can be taken small after fixing
the base length. For the sine and cosine partitions varying
by $B/R$ per changed sign, up to a common sign, the quadratic
localization error is
$$
                    C(B/R)^2(E+t^{32}R).                        \tag{1}
$$
Walks are bounded. For bridges use the two weighted diagonal
terms in (6) of [the local count argument](README.md#local-replacement-including-the-boundary-bridge)
and enlarge the test interval by one site. The lift preserves
carrier sites. Each remainder piece on $X$ preserves parity
and changes at most $|X|$ signs up to a common sign. On
each fixed exterior and local parity subtract a common value
of each multiplier with residual norm $O(B|X|/R)$ before
the double commutator. The diagonal carrier projectors used
in the squared estimates commute with these multipliers,
so (5) of that proof acquires the squared factor. Summing
as there proves (1). This does not use a bound on the absolute
matrix row sums of large supported interactions.

The overlapping interval criterion with energy scale one
therefore gives a positive cost for odd total parity, which
forces a sign mismatch around the ring. In a rotated ground
state each dyadic test at length $R$ fails with probability
at most $Ct^{32}/R$ by (1) at the last partition. The
[nested interval argument](../marker_order_20261218/PARITY.md#odd-sectors-and-uniform-control-of-strings)
gives $\Pr(N_I\ {\rm odd})\le Ct^{32}$ uniformly for every
interval. Indeed, apart from the sum of those probabilities
over a bounded cover and the two endpoint chains of nested
intervals, the two signs equal their base majorities unless
there is a carrier in a base interval. The latter probability
is $O(t^{32})$ at fixed base size. The charge parity gap is
unchanged in the physical frame.

Index the sites by $0,\ldots,L-1$. On even total parity set
$$
 F=L^{-1}\sum_{j=0}^{L-1}(-1)^{\sum_{a=0}^{j}N_a},\qquad
 V_l=\exp\left(\frac{i\pi l}{L}\sum_{j=0}^{L-1}j\mathcal Q_j\right),
 \qquad W_l=V_l F^{\,l\bmod2}.
$$
For a rotated ground vector $\psi$,
$\langle F^2\rangle\ge1-Ct^{32}$ by the interval parity
bound. Translation to the right conjugates $F$ to
$(-1)^{N_0}F$ by shifting all cuts. It conjugates $V_l$ to
$e^{-i\pi l Q/L}(-1)^{lN_0}V_l$. Thus $W_l\psi$ has exactly
the announced momentum and norm bounded away from zero.

## Cost in the rotated Hamiltonian

Write $\widetilde H$ for that Hamiltonian. In the sum of
the two trial energies above the minimum we may subtract
the anticommutator with $W_l^\dagger W_l$ using the ground
equation. Thus each local summand $A_X$ contributes the
expectation of
$$
 W_l^\dagger A_X W_l+W_{-l}^\dagger A_X W_{-l}
                      -\{W_l^\dagger W_l,A_X\}.                 \tag{2}
$$
All labels can be taken charge and parity preserving, using
onsite symmetry averaging if necessary. For each summand
move the numbering seam to just before its support. The
combined $W_l$ changes only by a scalar on this sector, as
in the translation calculation. Let $G=F^{l\bmod2}$ in the
new numbering. Then (2) equals
$$
 G(V_l^\dagger A_X V_l+V_l A_X V_l^\dagger-2 A_X)G
                                 -[G,[G,A_X]] .
$$
The phase second difference costs at most
$C l^2 |X|^4/L^2$ times the local norm by integrating the
second derivative: the local exponent before multiplying by
$\pi l/L$ has norm $O(|X|^2)$. In the double commutator
one can omit every prefix sign with cut beyond the support,
since these commute with both $G$ and $A_X$. The remaining
sum has norm at most $|X|/L$ and the commutator vanishes for
even $l$. The same bounds multiply any estimate with diagonal
carrier weights on input or output because these weights
commute with every inserted multiplier. In particular the
local Cauchy–Schwarz estimates of [the rotation](README.md)
retain this overall factor.

For $H_0$ the bounded off-diagonal terms are controlled by
the two carrier probabilities, the bridge by the high-bond
squares, and the diagonal terms commute. For the remainder
use (5) of the rotation proof with polynomial range factors
absorbed. Together their cost in (2), summed over the ring,
is at most $Ct^{32}l^2/L$ by (3) there.

For the neutral lift use its [Taylor expansion](BAND.md#why-the-next-odd-order-drops-out).
The singleton and order-$\tau$ terms are diagonal in the
material sector $3J$: there are at least five markers after
applying the channel and the leading return is scalar on
each mask. They contribute zero to (2) as whole operators
on this sector. The order between $\tau$ and $\Delta$ is
absent by the one-conversion parity argument. This last
fact also holds on small masks since every effective source
has one A head. The remaining lift has exponentially weighted
norm $O(\Delta)$ and contributes at most $C\Delta l^2/L$.
Each of the two trial excesses is nonnegative, proving the
claimed bound after normalization and undoing the rotation.

## How many new classes are forced

By (3) of [the band result](BAND.md),
$|\rho_L-\rho_0|\le C(t+1/J)$. Thus for nonzero differences
$l$ within the stated range the distance from $l\rho_L$ to
the integers is at least $c_0 |l|^{-\sigma}/2$ after choosing
$c_1$ small. The trial energies are inside the fixed low
window of [the exponential pairing theorem](ORDER.md),
since $l^2=O(J)$ for $\sigma\ge1$. This proves the count.

On a simple-crossing interval $\rho_0$ is an integer plus a
signed sum of the crossings divided by $2\pi$, by integrating
the step function of the negative rank around the circle.
There are equally many positive and negative jumps,
with no required ordering. In particular
the coefficient vector is nonzero and sums to zero. The
[single-field independence](../d7_equal_trimer_20261219/README.md)
makes $\rho_0$ a nonconstant analytic function there. Its
derivative vanishes only on a discrete set. On bounded filling
intervals the bad sets
$\{\rho:\operatorname{dist}(l\rho,\mathbb Z)<l^{-\sigma}\}$
have summable lengths for $\sigma>1$. Discard their limsup
and the rationals, then pull back by local inverse charts.
This proves the assertion for almost every field (intersect
over rational exponents decreasing to one). Finally choose
a quadratic irrational in an open filling interval avoiding
the finitely many pair-sum exceptions. Its integer quadratic
polynomial evaluated at the nearest rational with denominator
$l$ has magnitude at least $l^{-2}$, giving the $\sigma=1$
bound by the mean value theorem. This last choice only needs
pair separation and need not satisfy the all-order momentum
estimate.

Analytic proof by Codex (GPT-6), 2026-12-19. The earlier
[material twist](../d7_trimer_translation_20261207/README.md)
uses a different conserved quantity. Here the prefix factor
restores momentum covariance for half-integral local charges.
No independent review or new numerical assumption.

As a finite sign check, run `python3 twist.py` here (standard
library, under one second). [The script](twist.py) verifies the
combined phase under a one-site seam shift by integer arithmetic
for every even-total word of the four possible charge values on
3 through 8 sites, at $l=-3,-2,1$ (131,040 tests).
