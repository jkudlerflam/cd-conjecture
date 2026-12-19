# Binding of every fixed cluster just below the threshold

**[Proved.]** Use the [symmetric qubit blockade gas](README.md)
on the infinite line, $u=u_c-\delta$, $\delta\downarrow0$.
Then for every fixed $N\ge2$,
$$
   E_N=N E_1-\frac{b^2}{3h}N(N^2-1)\delta^2+o_N(\delta^2).       \tag{10}
$$
The constants are those of the [contact estimate](CONTACT.md).
Thus the binding relative to $N$ free atoms divided by
the pair binding converges to $N(N^2-1)/6$. In particular
the trimer binds by four times the pair binding in this
sense, or by three times that binding relative to the
atom and dimer threshold. For any nontrivial split into
smaller clusters, the bottom is strictly below the sum
of the separate bottoms for all sufficiently small
$\delta>0$ depending on $N$.

This is a statement about the specified number-conserving
effective model. The range of $\delta$ is allowed to shrink
with $N$. There is no inference about a trimer at $u=1$
from this asymptotic formula.

## Ordered-gap trial

The lower bound is [(5)](CONTACT.md). For the upper bound
work in the alternating gauge and in the translation
fibre of momentum zero there. Equivalently use total
momentum $N\pi$ in the original real gauge. Write
$j_i=x_{i+1}-x_i-1\ge1$ for the $N-1$ gaps with one
unit removed. Use the squared norm summed over all these
coordinates, one representative per translation orbit.
This is also the limiting Rayleigh quotient convention
on the line, by first truncating the gaps and then
using longer and longer intervals for $x_1$.
All the insertion identities still hold per translation
orbit. Fix the background modulo translation for
each insertion, possible since $N\ge2$.

For a fixed positive $a$ use the following trial state,
renormalized to unit norm:
$$
 \begin{split}
   G(j)&=\exp\left(-a\delta\sum_{i=1}^{N-1} i(N-i) j_i\right),\\
   F(j)&=G(j)\prod_{i=1}^{N-1}\omega_{j_i}
              \prod_{i=1}^{N-2} l(j_i+j_{i+1}),\\
   l(s)&=\max\{0,\min\{1,\log(s/R)/\log R\}\},\qquad
                        R=\delta^{-1/4}.
 \end{split}                                                     \tag{11}
$$
The factors $\omega$ from (6) supply the exact resonant
boundary layers. The logarithmic factor suppresses
simultaneous close contacts at negligible derivative
cost. This step is important because simply multiplying
the pair profiles could incur a three-particle cost at
the very order being evaluated.
## Estimates for (11)

All constants here may depend on $N,a$. In the probability
law proportional to $G^2$ the gaps are independent
geometric variables. A specified gap has mass $O(\delta)$
per value, and a specified sum of two adjacent gaps has
mass $O(s\delta^2)$ at value $s$. Thus
$\|F\|/\|G\|\to1$, using $1-\omega_j=O(r^j)$ and
$\delta^2 R^4\to0$. We divide all the following arrays
by the common normalization $\|F\|$.

A one-site move changes any cutoff argument by at most
one. The mean square of the associated change in $l$
under this law is at most
$$
             C\delta^2\sum_{R-1\le s\le R^2+1}
                         {1\over s\log^2 R}
                =O(\delta^2/\log R).                            \tag{12}
$$
The same bound holds for the product, by boundedness.
All exponential ratios in one allowed step are
$1+O(\delta)$.

Fix the inserted particle $i$ and use a direct sum
over its backgrounds. On a finite interval of length
$m-1$ now write the normalized trial as
$$
              f_j=\omega_j\omega_{m-j} W_j,\qquad 1\le j<m .
$$
Indeed the two adjacent shifted gaps sum to $m$.
Suppress any profile on an absent end. For a missing
neighbour use the corresponding half-line with the
finite end at its actual side. The arrays $W$ have
bounded squared norm after summing backgrounds,
even if both adjacent profiles are removed. An
exponentially weighted sum of $|W_j|^2$ near either
finite end is $O(\delta)$ by the single-gap bound.
On every nonzero finite interval $m>R$.

On interior edges, increasing the position by one
multiplies the bare exponential by
$\exp(a\delta\theta_i)$, where $\theta_i=N+1-2i$.
The other gap profiles in $W$ are constant there.
By (12)
$$
       W_j-W_{j-1}=a\delta\theta_i W_j+o(\delta)
$$
in the summed Euclidean norm on these edges. In
particular the squared norm of the differences
weighted exponentially near either end is
$o(\delta^2)$ by the preceding weighted bound.
For each fixed exponential decay rate this also gives
$$
       \sum_{\rm backgrounds}\sum_{j=1}^{m-1}
           r^{2j}|W_j-W_2|^2=o(\delta^2)                        \tag{13}
$$
at a left end, and likewise at a right end. To see
this, telescope along the interval, square using at
most $j+2$ summands and sum the exponential tail for
each edge. Intervals with missing position 2 on the
left have zero trial for small $\delta$.

## Matching the completed square

Use $q,z,A,B,c$ as in (7). Put $\omega_0=0$ and
extend $W$ constantly by one step at finite ends.
The exact product difference is
$$
 q_j=d_j\omega_{m-j}W_j-d_{m+1-j}\omega_{j-1} W_{j-1}
          +\omega_{j-1}\omega_{m-j}(W_j-W_{j-1}).
$$
The first term differs from $A d_j$ by $o(\delta)$
in norm by (13), since $A=\omega_{m-2}W_2$.
The change of the opposite profile costs exponentially
little by $d_j=O(r^j)$ and $m>R$, including the last
edge. The second term works in reverse. On half-lines
the absent profile is constant one with zero derivative.
The last term is $a\delta\theta_i f_j+o(\delta)$ in
norm. In replacing $\omega_{j-1}$ by $\omega_j$ the
extra cost is $O(\delta^{3/2})$ by the weighted bound,
also covering the first edge. We have shown
$$
         z=a\delta\theta_i f+o(\delta),\qquad
               \|q\|=O(\sqrt\delta)                             \tag{14}
$$
in the direct sum for each $i$. Here $f$ includes a
zero on the final edge. The bound on $q$ uses the
$O(\delta)$ total squared endpoint amplitudes from
the geometric law.

Thus $c=f+O(\sqrt\delta)$ and the first differences
of $z$ have norm $o(\delta)$ by (14). Applying (8)
and then the last two lines of (7) gives
$$
 \begin{aligned}
  \mathcal M&=h a^2\delta^2\sum_i\theta_i^2+o(\delta^2),\\
  \mathcal U&=2a\delta\sum_i\theta_i^2+o(\delta),\\
  \mathcal D&=b\mathcal U+o(\delta).
 \end{aligned}
$$
Here $\mathcal U$ again uses the weighted difference
of the two endpoint squares. Taking $a=b/h$ in
$\mathcal M-\delta\mathcal D$ proves (10).

## Bound states in the momentum fibres

For completeness let $d_N=\min_{1\le i<N}(E_i+E_{N-i})$.
In each momentum fibre all essential spectrum is at
least $d_N$. Indeed a vector supported where
$\max j_i>L$ can be localized onto the $N-1$ regions
$j_i>L/2$ with energy error $O_N(L^{-2})$ times its
squared norm. Use the square-normalized list of ramps
rising from zero at $L/2$ to one at $L$. The difference
of the partition across an edge is $O_N(1/L)$ and
$1-\sum \chi_i(j)\chi_i(j')$ equals half the sum of
the squared differences. The hopping row sum is bounded.
On each resulting support there is no interaction across
the cut. Zero extension into two separate clusters gives
the lower bound $E_i+E_{N-i}$. For a fixed total momentum
one may first approximate by the long packets in $x_1$
used above. The complementary interior box is finite,
so the min-max principle gives the essential bound.

The strict difference of the cubic factors in (10)
puts the trial in the $N\pi$ fibre below $d_N$ by
at least $c_N\delta^2$. Hence some lowest eigenvalue
exists there below all breakup thresholds. This also
holds on an open neighbourhood of momenta by norm
continuity of the finite-hop phases. The fibre minimum
over the whole momentum circle is attained and agrees
with (10) to the order computed. No claim of an exact
global minimizing momentum for $N>2$ is needed.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
## Size of the relative state

In either the trial fibre or a globally minimizing
fibre, every normalized lowest eigenvector $\psi$
has
$$
             \sum_j \exp(c_N\delta\max_i j_i)|\psi(j)|^2
                        \le C_N .                              \tag{15}
$$
To see this take $L=C/\delta$ large enough that the
exterior lower bound just proved exceeds the eigenvalue
by $c\delta^2$. For any real bounded multiplier $W$,
the eigenvalue equation bounds the form above that
eigenvalue on $W\psi$ by a constant times
$\sum_{j\sim j'}|W(j)-W(j')|^2|\psi(j)|^2$. Indeed
symmetrizing each hopping entry gives the squared
difference, and the graph degree and entries are
bounded. Take $W$ equal to a ramp from zero at $L$
to one at $2L$ in $s=\max j_i$, times
$\exp(\alpha\delta\min((s-2L)_+,M))$. The cost is
at most $C'\delta^2+C'\alpha^2\delta^2\|W\psi\|^2$
since a step changes $s$ by at most two. Absorb for
small fixed $\alpha$ and send $M$ to infinity.

Conversely no individual gap is usually much shorter
than order $1/\delta$. In a fibre one uses the
complex wavefunction on each insertion interval with
the centre phase restored. The proof of (5) then
still gives $\mathcal M=O_N(\delta^2)$,
$\mathcal U=O_N(\delta)$ for such a state. Summing
$q=z+A d-B Rd$ from either endpoint and using
$\sum d=1$ bounds the probability that a specified
shifted gap is exactly $l$ by
$C_N(\delta+l\delta^2)$. Thus the probability it
is at most $\epsilon/\delta$ is at most
$C_N(\epsilon+\epsilon^2)$. The near-threshold
growth in particle number is quantified only one
fixed $N$ at a time.
