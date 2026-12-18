# Passivity at a marked rank

**[proved]** This step uses the bounded excess (3) of
[INTERVAL](INTERVAL.md). It explains why a local probe in physical
space may be used even when a material label has been singled out.
The rank cut below is an observable. Treating it as a parameter
commuting with the kinetic energy would give an incorrect proof.

## The local expressions

Choose a limit as in INTERVAL with a distinguished label $0$.
If desired retain a sequence of internal positive contractions $B_0$
by taking joint subsequential limits of local expectations with
$B_0$. The letter $B_0$ always acts on the internal space, independently
of the gaps. We write $\tau$ for the following sum over physical
centers in that limit. There is no division by the circumference.

At a cut between $x$ and $x+1$ define $P_j(x)$ by the condition
that the last particle at or before $x$ has label $j$.
To implement products of local fermion operators with these projections,
take an open interval of gaps from an exterior label $a$ to another
$b$, as in INTERVAL. Use ordinary physical fermions on the $M$
intervening physical sites. For any intermediate particle number put

$$
 P_j(x)=1_{\{a+\#\text{ occupied sites after the left endpoint
 through }x=j\}} .
$$

Here the count starts strictly after the fixed particle at $a$.
Translate the test fermion operators to the cut, so the left side
is $u\le0$ in coordinates $u=y-x$. Sum the expectation over cuts
$x$ in the interval. For a product with equal total creations and
annihilations, a finite rank restriction and bounded physical
support, this definition stabilizes when the two exterior labels
are far enough away. Indeed a site displacement by $d$ can skip
at most $|d|$ particles, and every inserted fermion changes the
count by at most one. The matrix elements all conserve the number
of particles in the open interval. Even products are independent
of the exterior fermionic ordering. Increasing the interval just
moves its origin and changes the starting count. The definition
also gives positive forms for an operator changing the particle
number followed by its adjoint. There is no assertion that $\tau$
is a finite state on the unmarked physical algebra.

Suppress $x$ and set

$$
   \|D\|_j^2=\tau(D^\dagger P_j D),\qquad
   \|D\|_*^2=\sum_{j\in\mathbb Z}\|D\|_j^2.
$$

A monomial $C$ of left charge $d$ (creations minus annihilations on
the left) satisfies $P_j C=C P_{j-d}$. Consequently

$$
 \tau(P_j)=\langle 1+g_j\rangle\le C_0',\qquad
 \|CD\|_j\le\|C\|\,\|D\|_{j-d}.                              \tag{1}
$$

The expectation of the unbounded count here is in the limiting
state. All cut sums can first be truncated at bounded interval
length, using (3) of INTERVAL to pass to the full sum in the
limit state. A packet $a(f)$, or its adjoint, splits into two
such terms, each of norm at most $\|f\|_2$. We take $a$ antilinear.
Thus local seminorms extend continuously to packets in $\ell^2$.
For products of fixed degree the constant is independent of their
support. An internal contraction commutes with every physical
operator and every rank projection.

Let $h$ be the infinite hopping matrix of INTERVAL. For a smooth
packet $f$ supported in Fourier space in $h\ge\mu+\epsilon$,

$$
 \|a(f)\|_*^2\le C_0\|\widehat f\|_\infty^2/\epsilon.         \tag{2}
$$

Use $dk/(2\pi)$ and the unitary Fourier convention with that measure.
To prove (2), first sum over finitely many $j$ in a much larger
material interval. Use the compression of the translates $f_x$
to the intervening $M$ sites. The error for these ranks tends to
zero with the distance of the exterior labels to the chosen labels.
Indeed at a contributing cut there are at least that distance minus
two physical sites on either side. The omitted $\ell^2$ tails are
small by (1), also for the compressed packets since splitting by
side works separately at each cut. The sum of the rank projections
is at most one. The sum over all translates of
$|f_x\rangle\langle f_x|$ has symbol $|\widehat f|^2$, dominated by
$\|\widehat f\|_\infty^2(h-\mu)_+/\epsilon$. Now use (2)–(3)
of INTERVAL and increase the rank range. For $h\le\mu-\epsilon$
the identical bound holds for $a^\dagger(f)$ by the other positive
term in that trace identity.

A useful escape property is, for a translate $g_d(u)=g(u-d)$ of
a fixed smooth packet strictly above the sea,

$$
                  \lim_{d\to+\infty}\|a(g_d)\|_j=0             \tag{3}
$$

at each fixed rank, and likewise for a hole below the sea.
To see it use a second cut at $x+d$ **after** applying the packet.
On ranks $k\ge K$ at the second cut drop the first projection,
recenter the sum at $x+d$, and bound by the tail
$\sum_{k\ge K}\|a(g)\|_k^2$ in (2). For $k<K$ the segment of
$d$ sites to the right of the first cut contains fewer than $K-j$
particles after the operation. Before it there could have been at
most one more. Also the first rank before the operation is in
$[j-1,j+1]$. These preconditions are diagonal projections, so the
contribution is at most $\|g\|_2^2$ times the summed probability of
those preconditions. At fixed $K$ this tends to zero. Indeed in
the limiting gap state a fixed finite list of gaps is finite almost
surely and the number of possible first cuts is dominated by the
integrable $\sum_{i=j-1}^{j+1}(1+g_i)$. This proves (3), taking $d$
first, then $K$. For packets of infinite support the argument at
fixed $d$ follows by cutting off their tails using (1), before
sending $d$ to infinity. Recentering here is just a change of the
summed physical cut variable. It does not assume material translation
invariance.

## Passivity

For a finite physical polynomial $D$ preserving particle number
and a finitely supported real function $w$ of rank write
$P_w=\sum_j w(j)P_j$. Put $\delta=[d\Gamma(h),\,\cdot\,]$,
the commutator with the free physical hopping. Then

$$
          {\rm Re}\,\tau((P_w D)^\dagger\delta(P_w D))\ge0.   \tag{4}
$$

Here $\delta P_j$ only uses the hopping across the cut. For a precise
finite-volume justification, at each physical cut use $P_w(x)D_x$
as a test operator on the labelled cover. A number-preserving local
fermion operation replaces the occupations in its window, assigning
the same ordered labels to the new occupied sites. In this window
the hopping is the open free hopping. The seam can always be placed
outside the window. All commutators with hopping away from the
window and rank cut vanish.

To pass to the limit, multiply the test by a projection that the
hole count of a fixed enclosing material interval is at most $M_0$.
Choose its endpoints sufficiently far in rank that the test and
its hopping commutator do not reach the endpoints. This projection
commutes with the test. Sum the ground inequalities
$\langle X^\dagger[H,X]\rangle\ge0$ over physical cuts, allowing an
$o(1)\langle X^\dagger X\rangle$ error for the near-ground
eigenstates specified in INTERVAL. The summed norms are bounded
at fixed $M_0$ by a constant times the enclosed length bound.
The interaction term tends to zero since a fixed window can only
change a bounded number of contacts, and internal operators are
untouched. All summed products are bounded local gap expressions,
with the exterior root chosen beyond this interval. Only the two
boundary links can differentiate the count projection. These errors
are supported in counts $M_0-1$ through $M_0+2$, with size at most
a constant times $1+M_0$ for fixed enclosed rank length. This follows
by bounding the two links by their norms and counting the possible
cuts in that many sites, or by Cauchy–Schwarz on the adjacent count
blocks. After the local limit these errors vanish as $M_0\to\infty$
by the finite first moment in (3) of INTERVAL. This proves (4).
For fixed $w$, (1) also gives (4) for finite products of $\ell^2$
packets by approximation. The commutator acts by $h$ on a creation
and by $-h$ on an annihilation.

For $D=a^\dagger(g)a(f)$ with $f$ strictly above the sea and $g$
strictly below the support of $f$ in energy, both smooth,
$\|D\|_*+\|\delta D\|_*<\infty$ by (1)–(2). The same is true
if $g$ lies strictly below the sea and $f$ is above $g$ in energy,
by using disjoint supports and anticommuting the two packets.
Take $w(j)$ equal to one through $|j|\le R$, zero beyond $2R$,
with first differences at most $2/R$. Since crossing the cut shifts
rank by one, $\|\delta P_w\|\le 4/R$. Thus its contribution in (4)
is at most $4\|D\|_*^2/R$, by summing over ranks before removing the
cutoff. The other term converges by Cauchy–Schwarz. We obtain

$$
                   {\rm Re}\,(D,\delta D)_*\ge0.              \tag{5}
$$

Use (5) on $D_u=a^\dagger(e^{u h}g)a(e^{-u h}f)$ for $u\ge0$.
Then $\partial_u D_u=\delta D_u$, and $\|D_u\|_*^2$ is nondecreasing.
Differentiation in this seminorm follows from (1)–(2) and the fixed
spectral supports. But these bounds also force exponential decay
by the strict separation. We have proved

$$
                         \|a^\dagger(g)a(f)\|_*=0.            \tag{6}
$$

## Pauli exclusion removes the auxiliary packet

Take $f$ strictly above the sea. Choose one normalized smooth
packet $g$ in an open band between the sea and $f$, separated from
both. By (6) the same zero holds for every $g_d$. Using the CAR,

$$
 a(f)=a(g_d)a^\dagger(g_d)a(f)+a^\dagger(g_d)a(g_d)a(f).
$$

The first term has zero seminorm at every rank by (6) and (1).
In the second term anticommute $a(g_d)$ through $a(f)$ and use
(1) and (3). Its seminorm at any fixed rank tends to zero.
For a hole strictly below the sea apply the argument with particles
and holes interchanged, using an intermediate band below the sea.
Thus for $\Pi=1_{\{h<\mu\}}$,

$$
           \|a((1-\Pi)f)\|_j=\|a^\dagger(\Pi f)\|_j=0         \tag{7}
$$

for all $f\in\ell^2$ by density and (1). The two Fermi points have
zero measure. By (1) any fixed finite product on the left preserves
these zero seminorms. The same estimates apply with an internal
contraction. Using only number-preserving tests in passivity has
therefore sufficed to deduce both particle and hole constraints.
The next step is [removing the effect of the rank projection](PALM.md).
