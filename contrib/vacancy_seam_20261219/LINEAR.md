# A summable single-rank estimate linear in the interaction

**[Proved.]** Under the [absolute cover hypotheses](CONDITIONAL.md)
let $D_x(f)$ denote a physical particle or hole annihilator
in a smooth momentum packet at energy distance $\delta$
from the free Fermi points, in the precise convention
of [(4) of PACKETS](../vacancy_excess_20261218/PACKETS.md).
Use the chart truncation there. Take the supremum over
packets with those derivative bounds through order 12,
over both species, and over cut ranks on the **output**:
$$
 b_\delta=\sup_{j,f}\left(\sum_x\|P_j(x)D_x(f)\Psi\|^2
                                                \right)^{1/2}.
$$
Fixed multiples of the shell constants are allowed.
For $s^{2/3}\le\delta\le 2$ and every fixed $a$,
$$
 b_\delta\le C_a\min\left\{1,\,
        \frac{s}{\delta^2[\log(2+1/\delta)]^a}
                        +\frac{(N\delta)^{-8}}{\delta}\right\}.   \tag{4}
$$
On geometric scales, with the trivial bound below $s^{2/3}$,
this implies
$$
 \begin{split}
 \sum_\delta\delta b_\delta
                &\le C_a\sqrt{s}\,[\log(1/s)]^{-a},\\
 \sum_\delta\delta^2 b_\delta&=O(s),\qquad
 \lim_{u\downarrow0}\limsup_{s\downarrow0}
             s^{-1}\sum_{\delta<u}\delta^2 b_\delta=0 .         \tag{5}
 \end{split}
$$
The second line controls **one** annihilator with the
weights of [the insertion commutator](ISOMETRY.md).
The first line also improves each localized positive
kinetic square of [the rank estimate](../vacancy_rate_20261218/SHARP.md)
to $O_a(s[\log(1/s)]^{-a})$ for all fixed $a$.

## On a moving window

Use $n=\lceil A/\delta\rceil$ with the same sufficiently
large fixed $A$ as in PACKETS. Let $E_\delta$ be the
corresponding supremum with the squared rank seminorm
averaged over $n$ consecutive labels. For
$C_x(f)=V_{N\pm1}D_x(f)-D_x(f)V_N$ with the internal
insertion or passive register of PACKETS and the
interaction $V$ without the coefficient $s$, we have
$$
 \mathcal N_I(C(f))
            \le C_a n[\log(2+n)]^{-a}.                         \tag{6}
$$
The insertion label is within $O(n)$ of the window
and the same bound applies to the taper by a bounded
number of such windows.

Here are explicit rate details for the grouping
argument of [PACKETS](../vacancy_excess_20261218/PACKETS.md#a-commutator-estimate).
Write $q=\log(2+n)$, discard the part outside radius
$K n$ for $K=q^{a+2}$, and use groups of length at most
$1+n q^{-4a-10}$. The discarded part costs
$O(n K^{-9})$ by the linear-in-radius trivial estimate
and the scaled Fourier tail in PACKETS. There are
$O(K q^{4a+10})$ groups, and their Euclidean norms
sum to at most $C\sqrt K q^{2a+5}$. Within a group,
the terms meeting it or the insertion label cost
$C(1+n q^{-4a-10})$ times the group norm, hence obey
(6) after summation. For bounded $n$ enlarge constants.

For the remaining stretch the coefficient matrices
are consecutive differences of the material bonds.
The constant part with $\alpha$ telescopes. Apply
[(3) of the conditional estimate](CONDITIONAL.md#matrix-weights-and-arbitrary-subintervals)
on the entire interval of $O(K n)$ relevant ranks
with an arbitrarily high fixed logarithmic saving.
Indeed the rank before a group is the same on
input and output there, so these blocks are orthogonal.
Bounding the charge packet on each block leaves
only the maximum of the centred partial sums on the
input configuration, as in (3) of PACKETS. Summing
over $x$ also costs the normalized gap count of the
input taper enlarged by one, which is allowed in
our estimate. All factors $K$ and the group norm
sum are fixed powers of $q$, absorbed by increasing
the saving. Here $Kn\ll N$ and $Kn<1/s$ for small
$s$ in the stated range, so both the chart and the
logarithmic bound apply. This proves (6).

For the imaginary-time packet $f_u$ the right side
of (6) has the extra factor $C e^{-c\delta u/2}$,
by the same derivative bounds. Thus the semigroup
inequality (6) of PACKETS gives
$$
 E_\delta\le \frac{C}{n\delta} E_\delta+
  C_a\frac{s n}{\delta [\log(2+n)]^a}
                       +C\frac{(N\delta)^{-8}}{\delta}.
$$
The taper term only uses the commutator with the hop
at the cut and the supremum on a bounded number of
windows. Its constant is independent of $A$, so
absorb it by fixing $A$ large. Nothing in the integral
requires $\delta\gtrsim\sqrt{s}$ once $n\ll N$ and the
tail error is kept.

## Removing the loss from empty output stretches

The [recentering proof](../vacancy_rate_20261218/SHARP.md#proof)
with $g_j\le K_0$ on the output bounds that part of
the seminorm by
$C\sqrt{K_0+1}\,(E_\delta+(N\delta)^{-8})$.
Indeed the number of cuts of rank $j$ in the
recentering sum is at most $K_0+1$. The Taylor
estimates there need only $n\ll N$.

For the complementary part use the **energy of the
output**, instead of a probability tail on the input.
Place the internal insertion at the test rank.
Write $Y_x=D_x(f)\Psi$, $H'$ for the target lifted
Hamiltonian and $E$ for the absolute minimum. The
compression of $H'-E$ to $g_j>K_0$ is at least
$c K_0$ for $K_0$ larger than a fixed constant.
The insertion trial of [the gap-tail proof](../vacancy_excess_20261218/PACKETS.md#empty-intervals-have-uniform-tails)
works verbatim on any vector in this compression,
since the new particle count is allowed in the same
minimization. It works also with a passive register.

Project further onto $P_j(x)$, writing $Q_x$ for
this joint projection. The off-block part of the
hopping into $Q_x$ uses only the hops of particles
$j,j+1$ and hops across the cut. It has norm bounded
by a constant, and the contributing input ranks at
the cut are within one of $j$. The interactions do
not change charge configurations. Therefore
$$
 cK_0\left(\sum_x\|Q_x Y_x\|^2\right)^{1/2}
  \le C b_\delta+
               \left(\sum_x\|Q_x(H'-E)Y_x\|^2\right)^{1/2}.
$$
In these rows the chart commutator gives the packet
on $\pm h_{\rm f} f$, the Fourier truncation error
and $s C_x(f)\Psi$. Their summed norm is at most
$$
           C\delta b_\delta+C(N\delta)^{-8}+C s/\delta .
$$
For the first term use the product rule on the
shell. For the last term use only the trivial
single-rank commutator estimate. On a packet of
physical radius $r$, at most $C(1+r)$ contacts
can change, with input cut rank within one.
The CAR packet norm on the two sides of the
commutator, summed over the allowed input cuts,
costs a bounded factor by the gap moments.
Sum dyadic position tails to get $C/\delta$.
The chart and passive register are the same
through this row calculation, with the buffers
of PACKETS.

Take $K_0$ large **independently** of the shell
and absorb the multiple of $b_\delta/K_0$ after
adding the bounded-gap estimate. The extra term
$s/\delta$ fits (4) since
$\delta[\log(2+1/\delta)]^a$ is bounded. The
trivial rank bound follows from bandwidth and
the input gap moment. This proves (4) with no
power loss in $s$ even at fixed positive energy.

## Summing the bounds

The Fourier truncation term in the first sum of
(5) contributes $O(s^{8/3})$ on $\delta\ge s^{2/3}$
since $N\ge c/s$. Below this range use the trivial
bound for total $O(s^{2/3})$. Above $s^{1/4}$ the
first sum costs $O(s^{3/4})$ apart from truncation.
In the intervening shells use (4) with exponent
$2a$ and sum the smaller of $C\delta$ and
$C_a s/(\delta[\log(1/s)]^{2a})$. This gives
the first line by splitting at their crossing.
For the second line the omitted low scales cost
$O(s^{4/3})$ and the truncation cost is again
negligible. Use any exponent above one in (4)
and sum the convergent series in the dyadic index.
Finally the two square-root kinetic profiles are
sums of packets with weights $O(\delta)$ as in
[the energy proof](../vacancy_excess_20261218/ENERGY.md).
Apply the first line before squaring.

Codex GPT-6, 2026-12-19. Analytic proof.
No independent review.
