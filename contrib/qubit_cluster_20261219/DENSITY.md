# The dilute equation of state on both sides of unbinding

**[Proved, up to multiplicative constants.]** Let $e(\rho,u)$
be the thermodynamic ground energy per site of the
[effective qubit gas](README.md) at density $\rho$ and set
$$
   F(\rho,u)=e(\rho,u)-\rho E_1(u),\quad
   P(z,u)=\sup_{0\le\rho\le1/2}\{z\rho-F(\rho,u)\},\quad
   B(\rho)=\log(e/\rho).
$$
Thus the chemical potential is $E_1(u)+z$, and $P$ is the
zero-temperature pressure relative to the vacuum. The density
statements below hold for **every** maximizing density.
We use $e$ inside a logarithm for Euler's number.

## At and above the threshold

For $\kappa=u-u_c\ge0$, uniformly at small positive density,
$$
   F(\rho,u)\asymp \rho\,A_\kappa(\rho),\qquad
   A_\kappa(\rho)=\rho^2\left[
       B(\rho)^{-1}+\kappa+\min\{1,\kappa/\rho\}\right].          \tag{21}
$$
Hence for small $z>0$, if $A_\kappa(s)=z$ then
$\rho\asymp s$ and $P\asymp zs$. For $z\le0$ the vacuum
is the only maximizing density. In particular **at unbinding**
$$
 \rho\asymp\sqrt{z\log(1/z)},\qquad
 P\asymp z^{3/2}\sqrt{\log(1/z)}.
$$
The logarithm disappears at any fixed $\kappa>0$ as $z\downarrow0$.

## On the side with bound clusters

Write $\delta=u_c-u>0$, $\Lambda=\log(1/\delta)$.
For $\delta$ sufficiently small there is a fixed $a>0$ such
that whenever $-a\delta^2\Lambda\le z\ll1$, putting
$Z=\delta^2\Lambda+\max(z,0)$ gives
$$
       \rho\asymp\sqrt{Z\log(1/Z)},\qquad
       P\asymp Z^{3/2}\sqrt{\log(1/Z)}.                          \tag{22}
$$
At $z=0$ these are respectively $\delta\Lambda$ and
$\delta^3\Lambda^2$ up to factors. The
[vacuum boundary](PACKETS.md) is at a negative $z$ of
order $\delta^2\Lambda$ in magnitude. Equation (22)
does not determine the behaviour arbitrarily close to
that boundary or whether the onset there is discontinuous.

## Thermodynamic limit

Use open intervals with zero extension of the particles.
Energies per site are bounded uniformly at fixed $u$ by a
row sum estimate. A cut through the ring changes terms of
bounded total norm and embeds the periodic configuration
space into the open one. For the reverse thermodynamic
comparison one may leave three empty sites after every block.
Product states with fixed counts in the blocks then have
additive energies on either geometry, since hops out of a
block have zero expectation.

In detail, approach the open lower limit at any $0<\rho<1/2$
along a sequence of blocks of lengths tending to infinity
and densities approaching $\rho$. Repeat a fixed block
with padding in an arbitrarily long chain. To adjust the
particle count, replace a fraction by empty or maximally
filled blocks of the same length and padding. The fraction
needed tends to zero as the selected block length increases,
since the padded densities of the two alternatives tend to
0 and $1/2$. Rounding requires at most one partially filled
replacement and an unused terminal piece of bounded length
for each fixed block length. This proves the matching
upper limit along every sequence with the prescribed limiting
density. Mixing two block types gives convexity. At density
zero use the row bound $O(N)$, and at $1/2$ all but $o(L)$
gaps are two, so both the number of possible hops and the
diagonal deviation from $-2N$ are $o(L)$ uniformly.
This also proves the pressure variational formula by compactness.

## Proof of (21)

The relative form is $\mathcal M+\kappa\mathcal D$.
[Three-particle exclusion](EXCLUSION.md) gives the term
$\rho^3/B(\rho)$. To recover the detuning terms fix an
interior tagged particle. On its insertion interval of
length $m-1$ the Dirichlet bound yields
$\|f\|^2\le C m^2\|q\|^2$, where $q$ is the gradient with
zero endpoint extension. Also by (18), averaging after
telescoping $G=f/W$ from the left endpoint gives
$$
     \|f\|^2\le C(m|f_1|^2+m^2 M)
            \le C(m\|q\|^2+m^2 M).
$$
Thus $M+\kappa\|q\|^2$ controls $\|f\|^2$ times both
$\kappa/m^2$ and $\min(\kappa/m,1/m^2)$. On the support
of any configuration in $[1,L]$ the sum of the internal
$m$'s is at most $2L$. At least a fixed fraction of the
particles have $m\le8/\rho$ for large $N$. Summation
proves the lower bound. It remains valid up to close packing.

For the upper bound take $n=\lfloor\sqrt{B(\rho)}\rfloor$
particles in each block of length $\ell+3\approx n/\rho$
including padding. Mix the two neighbouring integer lengths
to obtain the density exactly in the limit. Equation (20)
of [the packet proof](PACKETS.md) applies with $\lambda\sim\rho$.
It gives a cost per particle at most
$C[\rho^2/B(\rho)+\kappa\rho]$. Alternatively, put just
one staggered sine wave in each block of length about
$1/\rho$. The one-particle critical form is bounded by
$u_c$ times the Dirichlet gradient form, giving
cost at most $C(1+\kappa)\rho^2$. The minimum gives (21).

For pressure, $A_\kappa$ increases and
$A_\kappa(t s)\le t A_\kappa(s)$ for $0<t<1$.
Testing a sufficiently small fixed multiple of $s$
gives $P\ge c z s$. At a maximizing density $F\le z\rho$
gives $\rho\le C s$ by the global lower bound. Also
$P\le z\rho$, proving the two-sided estimates.

## Proof of (22)

The [uniform lower bound with half the critical form retained](EXCLUSION.md)
and the same packet construction imply
$$
 c\rho^3/B(\rho)-C\delta^2\Lambda\rho
    \le F(\rho,u)\le C'\rho^3/B(\rho)-c'\delta\rho^2 .
$$
The lower bound holds at every density and the upper one at
small densities. Taking $\rho=t\delta\Lambda$ for a sufficiently
small fixed $t>0$ gives $P\ge c_0\delta^3\Lambda^2$ even at
$z=-a\delta^2\Lambda$ for sufficiently small $a$.
If $z\ge\delta^2\Lambda$ use instead a small multiple of
$\sqrt{z\log(1/z)}$. This proves the desired lower bound
on $P$ throughout. The global lower bound on $F$ implies
at any maximizing density
$$
       P\le C Z\rho-c\rho^3/B(\rho).
$$
Positivity gives the claimed upper bound on $\rho$ by
monotonicity of $\rho^2/B(\rho)$, hence also the matching
upper bound on $P$. Now $P\le C Z\rho$ gives the lower
bound on $\rho$.

All results concern the number-conserving second-order model.
They provide no charge or mode count by themselves.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
