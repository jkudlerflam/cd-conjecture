# The full spacing crossover and the second entropy plateau

**[Proved.]** Use [the same finite couplings](LOCAL.md).
Let $\theta$ be physical temperature and
$\lambda=\epsilon^2/\theta$. Define
$$
 \ell\ge5,\qquad q_\ell=\nu-G_{\ell-6},\qquad
 g_\ell=2^{\max(\ell-6,0)},\qquad
 \sum_{\ell\ge5} g_\ell e^{-\lambda q_\ell} r^\ell=1 .            \tag{14}
$$
Here $G_{-1}=0$, $G_j=1/(m+\delta-w^2G_{j-1})$ are
the [no-read inverse values](../d4_long_marker_20261219/SPACING.md#strict-concavity-with-both-reads).
The root $r=r(\lambda)$ is unique in $(0,1/2)$.
The unrestricted physical free energy **per site** satisfies
$$
       f(\theta)/B=\theta\log r(\lambda)
                    +o(\epsilon^2)+O(\theta e^{-c/\theta}).     \tag{15}
$$
The $o(\epsilon^2)$ is uniform in $\theta>0$ as $\epsilon$
decreases. At the colder spin scale use
[the sharper comparison](THERMAL.md).

At $\theta\downarrow0$ with $\lambda$ tending to a finite
nonnegative number use that limit in (14). In the physical
thermodynamic Gibbs state the local density matrices then
converge to a diagonal stationary renewal process:
* Viewed from a marker start, successive start spacings
  are independent with law $\pi_\ell=g_\ell e^{-\lambda
  q_\ell}r^\ell$. Conditional on them, all unguarded bits
  are independent and fair. A five-site spacing shares
  the guard. There are no free bits in that gap.
* Viewed from a physical site, bias its containing spacing
  by length and place the site uniformly in it. Marker
  density is $1/\bar\ell$ where $\bar\ell=\sum\ell\pi_\ell$.
  The entropy **per site** tends to
  $-\log r+\lambda \sum\pi_\ell q_\ell/\bar\ell$.

For $\epsilon^2\ll\theta\ll1$ this gives a second plateau
of $-\log r(0)\simeq0.707978437$ in natural units. Here
$r(0)^5+r(0)^6/(1-2r(0))=1$, and the mean spacing is
about $70.9554$ independent of the targeted $n$. In the
other direction $\lambda\to\infty$ in the crossover
function gives spacing $B$ and entropy $(n/B)\log 2$,
in agreement with the independent intermediate-scale
estimate. These limits do not assume fixed-temperature
long-range marker order.

## A uniform comparison before choosing the layout

For a legal word (bits and guarded four-runs only), write
$W$ for the sum of $q_\ell$ over marker spacings, or
zero for all bits. For any word erase all carriers outside
guarded maximal four-runs, replacing them by 1. Write $R$
for the resulting legal word and $h$ for the number erased.
The surviving runs and their positions are unchanged.

Use the [upper reduction and first gate](LOCAL.md#upper-reduction-and-the-first-gate)
with any large **fixed** cutoff $D$. We claim in this basis
$$
 \widetilde H\ \ge\ \epsilon^2 W(R)+c h-L e_D,\qquad
 \|P\widetilde H P-\epsilon^2 W\|_P\le L e_D,\qquad
 e_D=C\epsilon^2/D+C_D(\epsilon^3+\eta),                        \tag{16}
$$
for small enough $\epsilon$ depending on $D$. Here $P$ is
the entire legal space, $c,C>0$ independent of $D$. This
comparison does not shift by the supporting line.

Indeed keep the first gate's full second-order scalar on
every clean gap of length at most $D$. From a local coarse
zero the only first-order entry left is the far injection.
Pay it with a fixed fraction of the three-run price and
$C\epsilon^2$ per far marker as in the
[long-gap estimate](../d4_long_marker_20261219/FINITE.md#long-gaps-and-the-spacing-price).
Those markers start disjoint $D$-blocks. All first-order
entries needing coarse failures on both ends cost an
$O_D(\epsilon)$ fraction of their prices. Second-order
off-block entries can use another $O_D(\epsilon)$ fraction
and $O_D(\epsilon^3)$ per site. The coarse and high prices
control $h$, including all long edges. The remaining
bounded scalar terms agree with $W(R)$ except at most
$O_D(h)$ tests meeting an erased carrier and at gaps of
length $>D$. The former cost $O_D(\epsilon^2)h$, the latter
$O(\epsilon^2 L/D)$ since $G_j\le1/w$. Higher tails and
upper errors fit (16). This gives both bounds, using that
the far injection has zero compression on $P$.

There are at most $\binom Lh 2^h$ originals of a fixed
erasure at cost $h$, by specifying positions and A or B.
Thus min-max sandwiches the physical trace by the legal
one times factors between $e^{-L e_D/\theta}$ and
$e^{L e_D/\theta}(1+2e^{-c/\theta})^L$. Take the
thermodynamic limit, then let $\epsilon$ go to zero at
each fixed $D$ before sending $D$ to infinity. Equivalently
one may choose $D$ increasing sufficiently slowly. No
volume-dependent cutoff or adjustment of the physical
couplings is needed.
## Evaluating the legal trace

Write $F(z)=\sum g_\ell e^{-\lambda q_\ell}z^\ell$.
This increases from zero to infinity on $[0,1/2)$ by
boundedness of the gap prices, giving (14). The trace
on a labelled ring of length $L$ is
$$
        2^L+[z^L]\frac{zF'(z)}{1-F(z)} .
$$
Choose the spacing containing a distinguished site, then
choose that site's offset. This also counts configurations
with a nontrivial translation stabilizer correctly. The
unique smallest modulus pole is simple at $r$, since the
support includes 5 and 6, and its principal term is
$1/(1-z/r)$. Thus the per-site log trace tends to $-\log r$,
giving (15). Differentiating the root, or taking secants
in (15) at nearby multiples of $\theta$ by concavity,
gives the asserted entropy limit for bounded $\lambda$.
Here the errors are $o(\theta)$ and the limiting function
is differentiable. At large $\lambda$ use
$q_\ell+\kappa'\ell\ge c|\ell-B|$ with equality to
zero at $B$ in the shifted price. Thus
$r e^{\lambda\kappa'}\to g_B^{-1/B}$ with exponentially
small corrections, and the limiting entropy follows.

## Local physical states

For clarity take long periodic Gibbs states with bounded
$\lambda$, then $\epsilon,\theta\downarrow0$. The proof
also works on any diagonal sequence of lengths tending
to infinity by taking $D$ sufficiently slowly. Rotate
as in (16). Average the resulting density matrix over
translations. The lower comparison operator in (16) is
translation invariant, and averaging only increases
entropy. At fixed $D$ each fixed marginal differs from
the original physical marginal by $O_D(\epsilon+\eta)$
by the gate norm bounds.

The variational identity for the diagonal comparison
$\epsilon^2 W(R)+ch$ and the upper trial in (16) show
that the relative entropy per site of the averaged state
against that comparison Gibbs state tends to zero.
Indeed the free energy excess per site is at most
$2 e_D+\theta\log(1+2e^{-c/\theta})$. The mean erased
fraction also tends to zero by the same lower bound,
bounded prices and entropy at most $L\log4$.

Dephasing in the word basis splits the relative entropy
into the entropy increase from dephasing and a classical
relative entropy. Both are nonnegative. The entropy
increase on a union of disjoint blocks dominates the sum
of the individual increases, since dephasing cannot
increase their mutual information. Tiling with any fixed
block and using translation invariance shows its entropy
increase tends to zero. Hence every limiting marginal is
diagonal, by strictness of dephasing away from diagonal
states. Erasure changes the diagonal marginal by vanishing
total variation. Its change in entropy per site tends to
zero too, since the erased positions of mean fraction
$p$ and their two labels require entropy at most
$L(H_2(p)+p\log2)$ with $H_2$ binary entropy.

Any stationary subsequential limit of the erased words
therefore maximizes entropy rate minus $\lambda$ times
mean spacing cost per site, with value $-\log r$.
Indeed the finite Gibbs variational expression tends to
this value after discarding the nonnegative erasure cost,
using the legal trace as upper bound. The energy density
passes to the limit by truncation at $D$ with $O(1/D)$
error. The limiting entropy rate is at least the limsup
of the finite per-site entropies by partition into blocks
and then taking the infimum over block lengths.

Here is a direct uniqueness argument. A stationary
component without markers has entropy at most $\log2$,
strictly below $-\log r$. Otherwise almost every site
is between consecutive markers by recurrence. Conditional
on a marker at the origin, encode the next tile by the
letters **after** this initial A through the first A
of the next marker, including that letter. This code is
prefix-free (the first three A's and the following guard
are compulsory). Give each individual codeword of length
$\ell$ probability $e^{-\lambda q_\ell}r^\ell$.
Use the conditional probabilities of this code as a
predictor of the next site given the full past, restarting
at each marker. By the entropy inequality the entropy
rate is at most its mean log loss. Summing the losses
through a tile gives exactly $\lambda q_\ell-\ell\log r$.
By stationarity the per-site loss is the conditional
mean per tile times the marker density, with mean tile
length reciprocal to that density. Both facts follow
by partitioning sites by their offsets from the previous
start. The entropy rate here is the conditional entropy
of one letter given the past, by the chain rule and
decreasing finite-past entropies. Equality forces the
same conditional probabilities almost surely at each
step, hence independent coded tiles viewed from a start.
Mixtures with the marker-free component give a strict
loss by conditioning on that component (at most one bit
of extra entropy per ring). This proves the local claim.

## Reproduction

Run `python3 spacing_gibbs.py` here with the standard
library in a few seconds. The [check](spacing_gibbs.py)
compares direct physical marker sets and cyclic tilings
by spacing multiset exactly for $L=5,\ldots,16$.
It then evaluates (14) at the central price, with $w=1/4$
and lengths through 6000, using the geometric tail bound
in the script. The [numerical examples](spacing_gibbs.txt)
illustrate the analytic limit. Codex GPT-6, 2026-12-19.
No independent review.
