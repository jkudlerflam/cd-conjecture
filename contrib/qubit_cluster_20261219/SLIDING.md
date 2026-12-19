# Vanishing angle detuning fixes the full critical interval state

**[Proved.]** In the physical [qubit chain (23)](REDUCTION.md)
replace the forward coefficient $iu/2$ in $W$ by
$iu e^{i\theta}/2$. Use the [critical thermal window](CRITICAL_HEAT.md)
with $B=\log(1/\lambda)$ and
$$
 u=u_c+\beta\lambda/B,\qquad
 |\theta|=o(\sqrt{\lambda/B}),\qquad
 0<|\epsilon|=o(\lambda/\sqrt B).
$$
Recenter the chemical potential at the actual one-particle
bottom. In the staggered gauge write
$$
   E(q)=-2u\cos(q-\theta)+2\cos(2q),\qquad
   \mu=E(k)+w\lambda^2/B,\qquad k=\arg\min E .
$$
Here take the branch near zero. The minimum is unique
by strict curvature and compactness at $\theta=0$, and
$k\sim u_c\theta/(u_c-4)$ by stationarity for nonzero
angles tending to zero.

The pressure and density limits (P) still hold, with the
vacuum subtraction below. Use the new gauge
$b_j^\dagger\mapsto e^{-i\pi/4}(i e^{-ik})^j b_j^\dagger$
for interval states. In translation-invariant equilibrium
states with a converging scaled density, if also
$$
                     \liminf |\theta|/\lambda>0 ,
$$
the full limiting state (T) is **number diagonal**. Thus
the physical interval entropy at fixed scaled length $R$
converges to the Shannon entropy of the Poisson or mixed
Poisson count law (R). In particular away from coexistence
at positive scaled density $p$, after this limit the
entropy grows as
$$
                   \tfrac12\log(2\pi e\,p R)+o(1)
                          \qquad (R\to\infty).
$$
This last coefficient comes from count fluctuations.
There is no identification with a conformal entropy
coefficient, or with the finite-density two-valley regime.

## Control of the tilted hopping

In the new gauge the two forward matrix entries of the
effective gas are
$$
    -u\cos(\theta-k)+2i\sin(2k),\qquad
                       \cos(2k)-i\sin(2k).
$$
Indeed $u\sin(k-\theta)=2\sin(2k)$. After subtracting
the new atomic bottom the difference of the **real**
parts from the symmetric excess is bounded by
$C\theta^2\mathcal D$. Both changes are quadratic and
the second-step gradient norm squared is at most four
times the first, by zero extension in each tagged
interval. The imaginary difference there is
$$
        2\sin(2k)\operatorname{Re}
                        \left(i\sum_j\bar q_{j+1}q_j\right).
$$
Expand $q$ as in (7). Each individual real profile
times a complex scalar has zero such expectation.
The two opposite profiles have overlap at most
$C m_0 r^{m_0} U$ including one-step shifts, where
$m_0$ is the interval parameter. This is bounded by
$C\sqrt{M\|q\|^2}$ since $r^{m_0}U\le CM$ and
$U\le C\|q\|^2$. Cross terms with the residual have
the same bound by (7), using also $\|z'\|\le C\|q\|$.
For the free whole line the critical form directly
controls the gradients. Summing, the change per site
is bounded by
$$
                  C(\theta^2 d+|\theta|\sqrt{m d})               \tag{U}
$$
in the notation of (Q). Work on the line after a cut
if the gauge has a seam on the ring.

Since $d\le C(\lambda\rho+B m/\lambda)$, (U) is at
most $o(1)(m+\lambda^2\rho/B)$ by the angle hypothesis.
Thus the same argument as in (Q) bounds both optimizing
sequences, and the change is $o(\lambda^3/B)$. Each
near-maximizer remains one at zero angle in the new
gauge to that accuracy. This transfers the gas pressure
and [interval results](POISSON.md).
## Physical source subtraction

Work **before** the last on-site gauge. At total momentum
zero in the physical coordinates the two-particle gap
matrix $J$ on separations $d\ge2$ has diagonal
$-2\mu-2\mathbf1_{d=2}-(2/3)\mathbf1_{d=3}$ and hops
$-2u\sin\theta,-2$ by one and two, respectively.
These are twice the real parts of the physical forward
hops in scaled units. By the [cubic calculation](../cusp_validation_20261109/PROOF.md)
the vacuum source is
$$
 v=2u\sin\theta\,e_2+\tfrac43 e_3 .
$$
Use the same definition of subtracted pressure as in
[the source proof](SOURCE.md) with
$$
             \gamma_\theta=-2\mu-14/3-v^tJ^{-1}v .
$$
The inverse is uniformly exponentially localized on
this source. Indeed $\mu<-6$ and the diagonal dominates
the hopping row sums by a fixed positive margin for
small angle. Expand after factoring out the diagonal,
using the finite hop length. The same proof bounds
the first $\mu$ derivative.

Use the pair coefficients $J^{-1}v$ in the source
rotation, with no alternating phase in physical
coordinates. The second-order vacuum scalar before
this rotation is unchanged at $-2\mu-14/3$, because
one nearest hop cannot map one adjacent pair to
another. The commutator square completion subtracts
$v^tJ^{-1}v$ per site. The residual raising term has
zero empty column. All number-change rules and the
local probability bounds for (27) are unchanged.
In particular the critical form used in that error
estimate is the **symmetric** one in the new gauge.

Now repeat the [physical state comparison](SPIN_COUNTS.md#mapping-the-actual-state-into-the-gas)
with (U) added. All rotations before gauging, including
periodic truncation of the new source, are translation
invariant. After number averaging the interval marginals
are translation invariant in the bulk. On a finite
ring one may take $k$ rounded to the nearest multiple
of $2\pi/L$ when $4\mid L$. This preserves covariance
exactly and changes the comparison by $O(1/L)$ per
site. The bulk-first limit removes the rounding,
also on each fixed interval. The same estimates and
the reverse variational comparison with gas states
prove (P), the density secants and the transfer to
physical intervals. At $\theta=0$ the formula reduces
to the earlier odd-separation inverse.

## Sliding the interval

In the new gauge, translating by $j$ sites rotates the
number phase by $\pm(\pi/2-k)j$. A limiting family of
interval states is again supported on the constant
modes by the symmetric near-maximizer comparison.
It restricts identically to any translated subinterval
of a given length, by the same splitting rule as in
[the coherent representation](SPIN_COUNTS.md#coherent-state-representation).
This holds also for offsets $j$ varying with $\lambda$
provided $\lambda j$ stays bounded and converges.
Restrict from a single larger scaled interval and
use continuity of the restriction on constant modes.

For any desired angle modulo $2\pi$, choose $j$ a
nonnegative multiple of four with $|k|j\le2\pi+4|k|$
so that the phase rotation approximates it with error
at most $4|k|$. Then $\lambda j$ stays bounded by the
lower angle hypothesis. Pass to a further subsequence
to make it converge. The translated limit is both
unchanged by restriction and rotated by the requested
angle. Thus every limit is invariant under the whole
number circle and is exactly (R). The entropy comparison
is unchanged by the on-site gauges.

Finally for a Poisson variable $Y$ of mean $x=pR$ the
entropy equals $x-x\log x+\mathbb E\log(Y!)$. Apply
Stirling's expansion on $|Y-x|\le x/2$ and Taylor
expand $Y\log Y$ through second order. The variance
$x$ gives the correction $1/2$ and the absolute cubic
remainder is $O(x^{-1/2})$ by the fourth central moment
$3x^2+x$. The tails are exponentially small by the
moment generating function. This proves the stated
large-$R$ law.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
Run `OPENBLAS_NUM_THREADS=1 python3 sliding.py` here with
[these packages](requirements.txt), a few seconds. The
[source check](sliding.py) compares every pair creation
entry to the physical spin matrices and computes the
vacuum shift from the even and odd gap channels together.
[Output](sliding.txt) at $u=4.45$, $\mu=-7.1$ and four
angles uses lengths 8, 12, 16 and a half-line truncation
through separation 97.
