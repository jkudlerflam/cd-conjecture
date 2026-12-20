# A quantitative pair estimate from the box count

**[Proved.]** Use the symmetric staggered gas and
[notation (Q)](CRITICAL_HEAT.md#compactness-in-the-critical-window).
Suppose a translation-invariant bulk state, allowing a number
phase on translation, satisfies
$$
 B=\log(1/\lambda),\qquad
 m=O(\lambda^3/B),\quad \rho=O(\lambda),\quad d=O(\lambda^2).
$$
Here $m$ is the **critical** form density regardless of the
Hamiltonian used to prepare the state. Take the thermodynamic
limit first. Write $J=\lfloor R/\lambda\rfloor$ and $N$ for
the count on $J$ consecutive sites. Uniformly for
$1\le R\le B^{1/7}$,
$$
 \frac{d}{2b\lambda^2}=
       \frac{\mathbb E[N(N-1)]}{R^2}+O(1/R).                    \tag{BP1}
$$
The coefficient $b$ is from [the resonant profile](CONTACT.md).
No independence or concentration of the count is assumed.

## Moving off the contact

We can assume $R$ large. Set $S=\lfloor J/R^2\rfloor$.
Let $P_t$ be the probability per site of a consecutive pair
at separation $t$, with its left member at that site. If $u_0$
is the sum of the contact weights $U$ per site, then
$u_0=2 P_3/\omega_2^2$ and
$$
 d=b u_0+O(m+\sqrt{m u_0}).
$$
These follow from [the tagged identity (7)](CONTACT.md).
In particular $u_0=O(\lambda^2)$ by absorption. We claim
$$
 \frac1S\sum_{t=S}^{2S-1} P_t
                  =u_0/2+O(\lambda^2/R).                       \tag{BP2}
$$

Tag the right particle, fixing its two neighbours and the
entire background. Use insertion sites $1,\ldots,l-1$
as in (7), so that separation $t$ from the left neighbour
corresponds to site $t-1$. Work on the line by cutting a large
ring with end errors going to zero first. Ignore intervals
without a left neighbour. In intervals $l\ge4S$ the left
amplitude $A=f_2/\omega_2$ satisfies
$$
 \|f_{t-1}-A\|\le C\big(\sqrt{SM}+r^{S-2}\sqrt U\big)
     \qquad(S\le t<2S),
$$
using $0<r<1$ of (6). Indeed telescope $z$ from (7)
and sum the unused profile tails. The same estimate holds
with no right neighbour. The total error in squared norms
per site is at most
$C(Sm+\sqrt{Sm u_0}+r^{S-2}u_0)$ by Cauchy-Schwarz.
It is $O(\lambda^2/R)$ since $Sm=O(\lambda^2/(RB))$.

On the remaining intervals the total left weight per site
is at most $C S\log(eS)m$ by the
[short-interval dyadic estimate](EXCLUSION.md#paying-for-the-detuning)
with cutoff $4S$. The summed squared mass of their insertions
per site is at most $C S^2\log(eS)m$ by (15), as the two
neighbours and the tagged particle form a short consecutive
triple. Dividing by $S$ bounds their contribution to the
average on the left of (BP2). Both errors are $O(\lambda^2/R)$,
which proves the claim.

## Measuring the same pairs inside the interval

Let $Q$ count consecutive pairs in the interval at separations
$S,\ldots,2S-1$. By translation invariance
$$
 \mathbb E Q=\sum_{t=S}^{2S-1}(J-t)P_t
             =JS u_0/2+O(1/R).
$$
Indeed $S/J\le R^{-2}$ and $JS\lambda^2=1+O(R\lambda)$.
We will prove that this expectation is
$(S/J)\mathbb E[N(N-1)]+O(1/R)$.

Use the two estimates from [the cubic box argument](BOX.md),
valid with just the stated form bounds,
$$
 \mathbb E[N^3;\ N\le R^2]\le C R^3,\qquad
 \mathbb E[N;\ N>x]\le C R^3/x^2\quad(x\ge6).
$$
The first follows by (BX3) with fixed $M_0$. The second
bounds the omitted tail of $\mathbb E Q$ by $C/R$ since
$Q\le N$, and that of $\mathbb E N^2$ by $C R$ by dyadic
summation. These estimates also give $\mathbb E N^2=O(R^2)$
and cover bounded $R$ in (BP1).

Purify and project the interval onto its constant-mode Fock
space as in (BX3). Let $\delta$ be the squared error. Then
$\delta=O(R^3/B+R\lambda)=O(R^{-4})$. Extend $Q$ by
zero on illegal words. On $N\le R^2$ the difference of
the two vectors after application of $\sqrt Q$ has norm
at most $R\sqrt\delta=O(1/R)$. The original squared
norm is bounded by (BP2), so the squared norm changes
by $O(1/R)$ as well.

At count $j$ the normalized constant mode samples $j$
independent uniform sites. Before imposing legality or
consecutiveness, the expected number of ordered pairs
with the second site $S$ to $2S-1$ steps to the right
of the first is
$$
        j(j-1)(S/J)(1+O(S/J)).
$$
Conditional on one such pair, another sample between
them has probability at most $2jS/J$ by a union bound,
and any collision or nearest-neighbour violation costs
$O(j^2/J)$. The total loss for $j\le R^2$ is $O(1/R)$
by the second and truncated third moment bounds, since
$(S/J)^2 R^3=O(1/R)$ and $R^4/J$ is negligible.
Here each projected sector weight is at most its original
probability. Substituting the original probabilities in
the main term costs at most $(S/J)R^4\delta=O(R^{-2})$.
This proves the expectation comparison. Since
$S/J=R^{-2}+O(1/J)$, inserting (BP2) and (7) gives (BP1).

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
