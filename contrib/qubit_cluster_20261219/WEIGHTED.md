# Count weights and a mode entropy bound

**[Proved.]** Write $B=\log(1/\lambda)$, $Z=\sqrt B$ and
$J_1=\lfloor1/\lambda\rfloor$. Work in the symmetric staggered
gas under the three bulk form bounds of [the pair estimate](BOX_PAIRS.md).
As in [the reserved estimate](RESERVE.md) call an edge far
when both sites have distance greater than $J_1/Z$ from
the remaining particles. This is a **smaller distance cutoff**
than in that estimate. Let $D_Z$ be the filled gradient sum
on those edges per site and $W_Z=BD_Z/\lambda^3$.
For any interval of $l$ sites put $s=l/J_1$. At $s\ge1$,
$$
 \mathbb E\frac{N_\perp}{1+N/s}
    \ \le\ C\left(s\lambda+\frac{s^3}{B}(W_Z+1/Z)\right),       \tag{WT1}
$$
where $N$ is its full count and $N_\perp$ is the population
orthogonal to its constant mode. The entropy per site $S_d$
satisfies for every fixed $\xi>0$
$$
          S_d/\lambda\le \xi W_Z+C_\xi/Z.                       \tag{WT2}
$$
If $W_Z=O(1/Z)$, the entropy of all orthogonal modes on
$sJ_1$ sites tends to zero for $1\le s=o(Z)$, with integer
site count. This last statement also applies to the physical
qubits of [the moving-gauge comparison](CUBE_SPIN.md) when the
rotated gas has these bounds.

## Occupation with the count in the denominator

Repeat [the restricted telescoping calculation](RESERVE.md#restricting-the-count-before-telescoping)
using the weight $(1+(N_I(Y)+1)/s)^{-1}$ on each squared
difference instead of the indicator. There are at most
$C(N_I(Y)+1)J_1/Z$ near edges, which after multiplication
by the weight is at most $CsJ_1/Z$. On the far term and
the two endpoint replacements use weight at most one.
The result is bounded by
$C(ld+l^3(D_Z+m/Z))$, giving (WT1).

A normalized mode orthogonal to the constant on this
interval has number operator $n\le N_\perp$ commuting
with $N$. Hence
$$
        \mathbb E\sqrt n \le
 C\left(s\lambda+s^3(W_Z+1/Z)/B\right)^{1/2},                   \tag{WT3}
$$
by Cauchy-Schwarz and $\mathbb E N/s=O(1)$.
For any one-mode state write $v=\mathbb E\sqrt n$.
Its entropy is at most that of the count law. Comparison
to weights proportional to $\exp(-a\sqrt j)$ gives bounds
$$
            C v^{5/6}\quad\text{and}\quad
            C(1+\log(1+v))
$$
each valid for every $v\ge0$. For $v$ small and positive
use $a=\log(1/v)$ since
$\sum_{j\ge1}\exp(-a\sqrt j)\le C\exp(-a)$ for $a\ge1$.
For other $v$ take $a=1/(1+v)$ and bound the partition
sum by $1+2/a^2$. A zero mean gives vacuum.

## A basis from interval halves

Split an interval into two nearly equal integer pieces,
recursing until each leaf has between $J_1$ and $2J_1$
sites. Use the normalized difference of the two child
constant modes orthogonal to their parent constant
at each internal node. This means the coefficients on
the normalized child modes are proportional to the
square roots of the **opposite** lengths, with opposite
signs. Together with the constant at the root and the
orthogonal modes within each leaf this is an orthonormal
basis. The leaf modes together cost $O(\log B/B)$
per leaf by [the Neumann sum](GROWING.md#entropy-estimate)
with geometric parameter $2\log B$. The small unweighted
errors $q_l$ there cost $O(B\sqrt\lambda)$ or less per leaf.
These estimates include the physical case.

Put $u=((W_Z+1/Z)/B)^{1/3}$, so $1/Z\le u\le C B^{-1/3}$.
At scale $s$ in the tree, (WT3) and the scalar bounds
give a cost per difference mode at most
$$
       C(s\lambda)^{5/12}+
       C\begin{cases}
          (su)^{5/4},&su\le1,\\
          1+\log(su),&su>1 .
         \end{cases}
$$
For the second line use $\log(1+x+y)\le\log(1+x)+\log(1+y)$.
For an interval of scaled size $r$, the number of nodes
at a level of scale $s$ is $O(r/s)$ with sizes within a
factor two of $r/2^j$ at depth $j$. Summing by subadditivity,
the total excluding the root constant is at most
$$
      C r\left(\frac{\log B}{B}+\lambda^{5/12}+u\right).        \tag{WT4}
$$
Indeed below $1/u$ the summands after division by $r$ grow
as $u(su)^{1/4}$ with the scale, and above it the sum of
$(1+\log(su))/s$ on dyadic scales is $O(u)$.

Use $r=\lceil B\rceil$ for the gas. The root constant
costs $O(\log B)$ by its mean. Subadditivity in space
and $C u\le\xi W_Z+C_\xi/Z$ by Young's inequality give (WT2).
When $W_Z=O(1/Z)$, (WT4) also tends to zero for $r=o(Z)$.

For the physical state in the latter range, use
[the power-accurate interval comparison](MIX_THIN.md#from-the-physical-chain-to-a-thinned-count).
Its trace error on any node is at most a power of
$\lambda$ times $O(1+s)$. This remains true on embedding
both states and measuring the mode. Their expectations
of $\sqrt n$ differ by at most the square root of the
product of the absolute mass difference summed over the
count law and the sum of their means, by Cauchy-Schwarz.
Both means are $O(s)$. Thus the extra entropy bound per
internal mode is smaller than every power of $1/B$ by the
first scalar estimate, using the sum bound for $v$.
There are $O(Z)$ nodes. This proves the physical claim.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
