# Physical count entropy up to the square-root logarithmic window

**[Proved.]** Use the [physical qubit interval hypotheses](MIX_THIN.md)
with bounded $\epsilon^2/e$, actual shifted chemical potential
in (29), $|k|=O(\lambda)$, translation-invariant equilibrium
and thermodynamic limit first. Write
$$
 B=\log(1/\lambda),\qquad Z=\sqrt B,\qquad
 1\ll R\ll Z,\qquad J=\lfloor R/\lambda\rfloor .
$$
In the positive phase $\Delta\ge c>0$, and near negative-detuning
coexistence $\beta\le-c$, $|\Delta|\le c'$ as in (DB1), put
$$
 p=\frac{-2b\beta+\sqrt{4b^2\beta^2+3C_3 w}}{3C_3},\qquad
 Q=(1-a)\delta_0+a\,{\rm Pois}(pR).
$$
Use $a=1$ in the first case and
$a=\min(1,\rho_{\rm spin}/(\lambda p))$ in the second.
Then on $J$ physical sites
$$
 d_{\rm TV}(N_I,Q)=o(1),\qquad
 H(N_I)=H_2(a)+\tfrac a2\log(2\pi e_{\rm nat}pR)+o(1).           \tag{SC1}
$$
The number-averaged state has the constant-mode mixture (MT2)
in trace norm and the same entropy. The **unaveraged** state
has these conclusions under the [additional temperature or
tilt conditions](ROOT_PHASE.md). In the strict vacuum region
$\Delta\le-c$, the physical interval tends to vacuum with
entropy $o(1)$ without extra assumptions. The latter holds
also at $w=0$, $\beta\ge0$ for $1\ll R\ll Z^{1/3}$, improved
to $R\ll Z^{1/2}$ when $\beta\ge c$.

The proof needs a count entropy argument uniform even as
$R/Z$ tends to zero arbitrarily slowly. A qualitative trace
comparison on its own would be insufficient.

## Two component laws

Use the [gas comparison](MIX_THIN.md#from-the-physical-chain-to-a-thinned-count)
after the quartet rotation. Its pressure error meets
[the square-root bound (SQ1)](ROOT_PRESSURE.md) even before
number averaging. The comparison back to physical counts
has a power of $\lambda$ in variation times $O(1+R)$, and
their means are $O(R)$. Thus count entropy changes by $o(1)$
by [the common-part bound](THIN.md#thinning-and-entropy).
The scaled density changes by a power of $\lambda$ as well.

Choose dyadic $S\asymp\sqrt{R Z}$ so $R\ll S\ll Z$.
Take a parent of $S J_1$ sites containing $I$, with
$J_1=\lfloor1/\lambda\rfloor$, and write $N$ for its count.
Let $D$ be $c_1 S<N\le C_1 S$ for small and large fixed
constants respectively. In the coexistence case use
$c_1=p_0/2$ of (DB1), and in the positive phase take $c_1$
below half the minimum occupied density $p$.
Taking $C_1$ larger than twice its maximum, (SQ1) gives
$$
 \mathbb E[N;D^c]\le C,\qquad
 \mathbb E[(N-pS)^2;D]\le CS,\qquad
        |\Pr(D)-a|\le C/\sqrt S .                              \tag{SC2}
$$
Indeed the upper tail first moment uses the squared deviation
on that tail. In the positive phase the omitted probability
is $O(1/S)$ by the full variance bound. Near coexistence
use the total first moment and the density comparison.

By [the weighted estimate (WT1)](WEIGHTED.md), since
$W_Z\le C/Z$, the parent has
$$
            \mathbb E[N_\perp;N\le C_1 S]\le C(S/Z)^3 .          \tag{SC3}
$$
Here $N_\perp$ is orthogonal to its constant mode. Thus
projecting in these count sectors onto the constant-mode
occupations, and restoring their original probabilities,
costs $O((S/Z)^{3/2})$ in count variation. The upper tail
probability also vanishes. Conditional on $N$ in the substituted
law, the child count has distribution $\mathrm{Bin}(N,r)$ with
$r=J/(S J_1)$. On $D$ the [weighted divergence estimate](MIX_THIN.md#entropy-with-a-varying-mixture-weight)
gives $O(R/S)$ against the Poisson law. On $D^c$ the weighted
mean after thinning is $O(r)$. Therefore the two actual
subprobability laws on $D$ and $D^c$ differ in total mass
norm by $o(1)$ from $\Pr(D){\rm Pois}(pR)$ and
$\Pr(D^c)\delta_0$ respectively. These are joint measurements
of commuting counts in the gas.

## No concentration of the occupied mass on a few counts

We prove, with $Y=N_I$ in the gas,
$$
    \mathbb E[(Y-pR)^2;D]\le C R,\qquad
                \sup_j\Pr(Y=j,D)\le C/\sqrt R .                 \tag{SC4}
$$
Use the normalized constant modes on $I$ and its complement
in the parent. Denote their annihilators by $b_1,b_2$.
The parent constant and difference modes have annihilators
$$
       a_0=\sqrt r\,b_1+\sqrt{1-r}\,b_2,\qquad
       d_0=\sqrt{1-r}\,b_1-\sqrt r\,b_2 .
$$
Other modes in the two parts have counts $k_1,k_2$ with
$k=k_1+k_2$. On $N=n$, $Y-rn$ is the sum of
$$
      (1-2r)n_{d_0}+\sqrt{r(1-r)}(a_0^\dagger d_0+d_0^\dagger a_0)
                            +k_1-rk .
$$
As in [the imbalance bound (SQ3)](ROOT_PRESSURE.md#controlling-the-imbalance-by-orthogonal-occupation),
its mean square at count $n$ is bounded by
$C(r(n+1)+(n+1)\langle N_\perp\rangle_n)$,
since $N_\perp=n_{d_0}+k\le n$. On $D$ the weighted
bound is $C(R+S^4/Z^3)=O(R)$ by (SC3).
Use (SC2) to replace $rN$ by $pR$. This proves the first claim.

For the second, project onto $n,k_1,k_2$ and use auxiliary
indices for purification. In each sector put $m=n-k$ and
write $v_j$ for the vector at $j,m-j$ in the two original
constant modes. The sectors with $m<c_1 S/2$ on $D$ have
total weight $O(1/S)$ by (SC3). In the others let $\mu=rm$,
bounded above and below by fixed positive multiples of $R$.
Writing $u_j=\|v_j\|$, and summing over these sectors,
$$
 \sum_{m,\mathrm{aux}}\sum_{j=0}^{m} (j-\mu)^2 u_j^2\le C R .
$$
Indeed $j-\mu=Y-rn-(k_1-rk)$ and
$\mathbb E[k^2;D]\le C S\mathbb E[N_\perp;D]=O(R)$.
The sector sums here include each count label once, with the
auxiliary vector norm accounting for multiplicities.

Outside $\mu/2\le j\le3\mu/2$ the total probability is thus
$O(1/R)$. On the central integer interval, for edges internal
to it,
$$
 \sum_{m,\mathrm{aux}}\sum_{j\ {\rm central\ edge}}
                      (u_{j+1}-u_j)^2\le C/R .
$$
To see this, the squared differences
$$
       \|\sqrt{(1-r)(j+1)}v_{j+1}
                  -\sqrt{r(m-j)}v_j\|^2
$$
sum to at most the weighted occupation of $d_0$ by ordinary
annihilation. Both coefficients on central edges are comparable
to $\sqrt R$ for small $r$, and their difference is at most
$C(1+|j-\mu|)/\sqrt R$ by subtracting squares. The claimed
bound follows by the reverse triangle inequality and the
preceding second moment. In each central interval of length
comparable to $R$, the maximum $u_j^2$ is at most
$C\|u\|_2^2/R+2\|u\|_2\|\nabla u\|_2$ by telescoping from
a point below the mean. Sum by Cauchy-Schwarz. Each fixed
$Y$ selects at most one $j$ in each sector, so the omitted
tails and this estimate give (SC4).

## Entropy at a growing mean

Compare the subprobability on $D$ to $\Pr(D){\rm Pois}(pR)$.
Both have the bounds (SC4), using Stirling for the second.
Remove their pointwise common mass. Each residual has the same
mass $d=o(1)$. For $d>0$ its normalized entropy lies between
$$
        \tfrac12\log R+\log d-C
                  \quad\text{and}\quad
        \tfrac12\log R+\tfrac12\log(1/d)+C .
$$
The lower bound uses the largest normalized atom. For the
upper bound, add independent uniform noise of width one to
the integer variable and compare to a Gaussian at its variance,
at most $C R/d$. Thus the two conditional entropies weighted
by $\Pr(D)$ differ by at most $C d(1+|\log d|)+H_2(d)$,
including the common-mass mixing error. This tends to zero
without any rate assumption on $R/Z$.

On $D^c$ the actual weighted first moment on $I$ is bounded
by (SC2) and the probability of any positive count there
is $o(1)$. Hence its weighted entropy is $o(1)$ by separating
zero and applying the geometric entropy bound on the remainder.
The test $Y>0$ identifies $D$ up to error $o(1)$, since $pR$
diverges. The chain rule and the Poisson entropy asymptotic
give (SC1) with weight $\Pr(D)$, which may be replaced by $a$
by (SC2), even after multiplying by $\log R$.

Finally [the physical orthogonal-mode entropy bound](WEIGHTED.md#a-basis-from-interval-halves)
gives $S(\Gamma_\perp)=o(1)$. For projection onto its vacuum
one also needs vanishing failure probability. In the gas it
follows directly from (SC3) since every mode on $I$ orthogonal
to its constant is orthogonal to the parent constant. The
upper count tail has vanishing probability and the physical
trace comparison transfers the statement. After number
averaging the vacuum projection is diagonal on constant-mode
counts, giving (MT2). For entropy the orthogonal count
entropy is at most the sum of the single-mode **count**
entropies in the proof of (WT4), which also vanishes.
The full count and constant-mode count then have entropies
differing by $o(1)$. Use subadditivity and the entropy triangle
inequality as in [the mode proof](GROWING.md). The vacuum
claims use the corresponding first moments from (SQ1) at
$s\asymp Z$ and these same entropy bounds.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
