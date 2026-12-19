# The logarithmic enhancement is sharp

**[Proved.]** In the [effective qubit gas on the line](README.md),
put $u=u_c-\delta$, $0<\delta\ll1$, and $\Lambda=\log(1/\delta)$.
There are positive constants independent of $\delta$ and $N$
such that for **all** $N\ge2$,
$$
     E_1-E_N/N\asymp\delta^2\min\{N^2,\Lambda\}.                  \tag{19}
$$
Here and below $\asymp$ means matching upper and lower bounds
up to fixed positive factors. In particular the chemical potential
for departure from the vacuum is
$$
  \mu_*=\inf_{N\ge1} E_N/N=\lim_{N\to\infty}E_N/N,\qquad
     E_1-\mu_*\asymp\delta^2\Lambda .
$$
The equality with the limit follows from subadditivity using
separated compact packets. A chemical potential above this infimum
allows repetitions of a negative-grand-energy packet at positive
density. Below it the open-chain grand energy is nonnegative
and a cut of the ring costs $O(1)$. No fixed set of few-particle
sectors suffices near unbinding. Reaching a fixed positive fraction
of the best energy gain requires at least order $\sqrt\Lambda$
particles, and this order suffices for some positive fraction.
These statements concern energies, without asserting stability
of a particular cluster size.

## Packets with a variable particle count

Use $n\ge2$ particles in an interval of length $\ell$, with
$\lambda=n/\ell$ small and $n\le 2\sqrt{\log(1/\lambda)}$.
There is a normalized packet with
$$
 \begin{aligned}
  \mathcal M/n &\le C\left(\ell^{-2}
                       +\lambda^2/\log(1/\lambda)\right),\\
  c\lambda &\le \mathcal D/n\le C\lambda.                         \tag{20}
 \end{aligned}
$$
The forms are taken on the line with zero extension, as in
[three-particle exclusion](EXCLUSION.md).

Take $g(x)=\sqrt{2/(\ell+1)}\sin(\pi x/(\ell+1))$ on
$1,\ldots,\ell$ and zero outside. Write $j_i=x_{i+1}-x_i-1$.
Use the [logarithmic cutoff](CLUSTERS.md) at $R=\lambda^{-1/4}$,
$$
    l(s)=\max(0,\min(1,\log(s/R)/\log R)).
$$
In the staggered gauge start with the unnormalized wavefunction
$$
  \sqrt{n!}\prod_{i=1}^n g(x_i)
      \prod_{i=1}^{n-1}\omega_{j_i}
      \prod_{i=1}^{n-2}l(j_i+j_{i+1}) .
$$
Its squared norm is at most one by ordering independent samples
from $g^2$. It tends uniformly to one in the stated regime.
Indeed the probability that some pair of samples is within
$R^2+4$ is at most $Cn^2 R^2/\ell=O(n\sqrt\lambda)$.
Off that event every cutoff is one and the product of profiles
is $1-O(n r^{R^2})$.

In the original independent law, two specified samples are at
distance exactly two with both in the central half with probability
at least $c/\ell$. Conditional on these two, the chance that
any other pair is within $R^2+4$ is $O(n\sqrt\lambda)$ by the same
union bound, including pairs with one fixed point. These events
with just one close pair are disjoint over choices of that pair.
On them the product of profiles is bounded below by a constant
and all the cutoffs are one. The two Dirichlet end edges at
contact in $\mathcal D$ therefore give the lower bound
$c n(n-1)/\ell\ge c' n\lambda$. Conversely, a specified pair
has probability at most $C/\ell$ of being at distance three.
Thus the total $\mathcal U$ of [the contact estimate](CONTACT.md)
is at most $Cn\lambda$, so (7) gives the upper estimate on
$\mathcal D$ once we bound $\mathcal M$.

Apply [(18)](EXCLUSION.md) on each insertion interval. A finite
interval with any nonzero value has $m=j_{i-1}+j_i>R$.
The exponential errors sum to at most $C n r^R$. For the
gradient of $G$ in (18), all remaining pair profiles are
independent of the moving particle and bounded by one.
Differences of the sine envelope cost at most
$Cn\|\nabla g\|^2\le Cn/\ell^2$. Indeed after expanding
the difference of the product, the term where the sine
changes has the other $n-1$ factors untouched. Sum over
the moving index and undo the ordering of the distinct
coordinates, which cancels $n!$, then drop all restrictions.
This also works across a boundary of the support.

A move changes only a bounded number of cutoff factors,
each with argument changing by at most one. For a triple
of ordered samples with $s=x_{a+2}-x_a-2$ the square of
such a difference is bounded by
$$
     C\,\mathbf1_{R-1\le s\le R^2+1}/(s^2\log^2 R).
$$
For three specified independent samples the probability of
that exact span is at most $Cs/\ell^2$ by summing over the
first point, the last point and at most $s+3$ middle positions,
including all six orders. Bound the sum over consecutive
triples by the sum over all triples of labels. The resulting
cost is at most
$$
       C\,\frac{n^3}{\ell^2}\sum_{R-1\le s\le R^2+1}
                \frac1{s\log^2 R}
           \le C'\frac{n\lambda^2}{\log(1/\lambda)} .
$$
This proves (20). In particular the normalization and all
cost bounds here are uniform in the growing packet size.

## Optimization

Set $n=\min\{N,\lfloor\sqrt\Lambda\rfloor\}$ and take
$\ell=\lceil1/(a\delta n)\rceil$ for a small fixed $a>0$.
Then $\lambda\sim a\delta n^2$ and $\log(1/\lambda)\sim\Lambda$
uniformly. Equation (20) gives
$$
     (\mathcal M-\delta\mathcal D)/n
            \le (Ca^2-ca)\delta^2 n^2 .
$$
Choose $a$ sufficiently small to make this negative.
Separated copies use at least half the $N$ particles,
and any remainder can approach the free energy per atom.
Together with [(16)](EXCLUSION.md) this proves (19).
The sharper [fixed-$N$ coefficient](CLUSTERS.md) remains
applicable when $N$ stays fixed.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
