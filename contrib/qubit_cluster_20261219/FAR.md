# Coherence through the square-root logarithmic scale

**[Proved.]** The [swap theorem](SWAP.md) still holds
with the weaker hypothesis
$$
                 \liminf |k|\sqrt B/\lambda>0 .
$$
Here $B=\log(1/\lambda)$, with all the physical assumptions
of [the angular law (29)](ANGULAR_SPIN.md). In particular
at $k\sim a\lambda/\sqrt B$ for any nonzero $a$ the
ground-state marginals have the full number-diagonal
Poisson limit, including the common random intensity
at coexistence. At $k=0$ the displacement result
below still applies, without determining the
ground-state phase law.

## Almost all gradient energy is near other particles

Work in the gas after the [state comparison](DRESS_STATES.md)
in the moving gauge, before number averaging. We need
only the range $|k|=O(\lambda)$, since the other
subsequences are covered by the swap theorem. Hence
we can work with the symmetric critical form $M$
using $c=1$. The difference in the real critical
forms costs $O(k^2 d)$ per site, and the imaginary
part costs $O(|k|\sqrt{md})$ by [the profile bound
(U)](SLIDING.md#control-of-the-tilted-hopping).
With $m=O(\lambda^3/B)$ and $d=O(\lambda^2)$ both are
$o(\lambda^3/B)$. These states are therefore near
optimizers in the [symmetric pressure limit](CRITICAL_HEAT.md).
Their number averages have the same energy and
count laws. In particular
$$
            Bm/\lambda^3\ \longrightarrow\ C_3\mathbb E X^3
$$
on every subsequence with limiting scaled density,
by [the separate energy limits](POISSON.md#separate-contact-and-kinetic-expectations).

Use $F_j(Y)$ of [the displacement proof](SWAP.md)
with an auxiliary space if necessary. For fixed
$\delta>0$, let $D_{\rm far}$ be the sum of
$\|F_{j+1}(Y)-F_j(Y)\|^2$ on edges with both
sites at distance greater than $\delta/\lambda$
from every remaining particle of $Y$. Then
$$
             D_{\rm far}/L=o(\lambda^3/B) .                    \tag{SW3}
$$
As usual, take bulk means on long rings first.
For each tag and fixed other particles the far
part on any legal interval is bounded by $C$ times
its critical cost by (18). The constant is absolute
because the profiles changed by inserting the tag
are local. Thus for some fixed small $a>0$,
$M'=M-aD_{\rm far}\ge M/2$ even interval by interval.

Here are the details that the [sharp triple lower
bound (G)](CAPACITY.md) holds for $M'$ when the
fixed flank span $s$ obeys $\lambda s\to r\in(0,\infty)$.
For the two outermost moving tags the profiles and
far tests require only the fixed flanks and particles
in between. The argument reducing to bounded
$s^2\log s\,M$ and all trace estimates hold by
$M\le 2M'$. In the annular energy estimate keep
only the three coordinate derivatives of the
relevant triple, enough for the radial derivative.
Choose the outer radius $2\eta s$ with
$10\eta(r+1)<\delta$. All unit edges for these
derivatives are within $\delta/\lambda$ of another
particle in that triple, even after restoring the
fixed coordinate offsets. They are disjoint from
the far edges and their insertion parameters exceed
$c_\alpha(\log s)^2$ at fixed angular cutoff $\alpha$.

For clarity, on each tagged interval meeting these
edges use (8) of [the profile estimate](CONTACT.md).
It provides coefficient $h-o(1)$ on **all** residual
squares of that interval. On the retained and far
edges, both end profiles in the residual are
exponentially small. Replacing the residual by the
ordinary difference there, and on far edges also
by the difference of $F$, costs $o(1)$ in its
coefficient and a norm error smaller than any
power of $1/s$. Indeed the error in each multiplier
is $O(\exp(-c_\alpha'(\log s)^2))$ and the number
of edges per word at fixed tag is bounded. The
two end amplitudes are controlled by the norm.
Choose also $a<h/2$. The unused residual squares
on far edges then pay the subtraction without
reducing the radial coefficient. Intervals missing
the retained edges have nonnegative remaining
cost. Summing over disjoint triple regions and
taking the same inner and outer averages proves
(G) for $M'$.

Now use the [span-measure summation](POISSON.md#a-lower-bound-sensitive-to-fluctuations)
at zero detuning in the **energy test** of these
same states. For a block of $K$ moving tags, each
term of $M'$ is counted $K$ times as before,
and one can drop all noncompact span ranges by
positivity. Hence
$$
 \liminf B M'/(\lambda^3 L)
       \ge C_3(K-2)\mathbb E X^3/K .
$$
Sending $K$ to infinity and using the value for
$M$ proves (SW3).

## Sliding through the full distance

For $1/\lambda\le T\le C_0\sqrt B/\lambda$ we claim
$$
                   \|(b_{j+T}-b_j)\psi\|^2=o(\lambda) .          \tag{SW4}
$$
Average over $j$ by covariance. For one displacement
call a pair $(j,Y)$ bad if the interval $[j-T,j+2T]$
contains more than $A\lambda T$ particles of $Y$,
where $A$ is large. On these pairs use only the
squares of the two original endpoint amplitudes.
Their average is $o_A(1)\lambda$ uniformly as
$\lambda\to0$, with $o_A(1)\to0$ as $A\to\infty$.
Indeed group starting sites into blocks of length
$T$ and enlarge each block to four times its length.
The two sums are bounded by twice the expected
enlarged count restricted to counts above
$A\lambda T$. Counts divided by $\lambda T$ on
these enlarged blocks are uniformly integrable.
This follows by covering by $O(\lambda T)$ unit
scaled intervals and using uniform integrability
of their counts from [the local limit](POISSON.md).
For example apply Jensen to the positive part
above a fixed cutoff for their average.

On all remaining pairs first replace the two
amplitudes by $F$ at cost $O(d)$ in mean square.
Telescope along the intervening edges, splitting
into far and near. The far contribution after
Cauchy-Schwarz and averaging is at most
$T^2 D_{\rm far}/L=o(\lambda)$ by (SW3).
For $0<\delta<1/2$ there are at most
$C(\delta/\lambda+1)A\lambda T$ near edges on
any such segment. Apply Cauchy-Schwarz with this
count and sum each squared edge at most $T$
times. By the full gradient bound for $F$, including
the filled holes, the result is at most
$$
           C A(\delta+\lambda)T^2m\le C' A(\delta+\lambda)\lambda .
$$
First take the scaling limit, then $\delta\downarrow0$
at fixed $A$, and finally $A\to\infty$. This proves
(SW4). Shorter displacements already satisfy it by
(SW1).

For the phase claim choose the multiple of four
in [the swap proof](SWAP.md) with the new lower
bound on $|k|$. It now suffices to take $T$ at
most a fixed multiple of $\sqrt B/\lambda$.
Equation (SW4) summed over a fixed scaled interval
makes the swap cost vanish. The physical transfer
and entropy argument are unchanged.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
