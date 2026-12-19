# The first binding cluster can require arbitrarily many particles

**[Proved.]** Use the [tilted resonance](RESONANT_ANGLE.md)
of the effective qubit gas. At $H=h_c$, $0<|k|\ll1$,
define
$$
     n_*(k)=\min\{N\ge2:E_N<N E_1\}.
$$
Here $E_N$ is the global bottom on the line. Then
$$
                     n_*(k)\asymp 1/|\sin(2k)| .                \tag{AA}
$$
In particular for any prescribed finite count there
are **open sets** of hopping amplitudes where every
cluster up to that count is unbound globally, yet
some larger cluster binds. The smallest binding cluster
lies below every breakup threshold. This strengthens
[three without two](TILT.md) to unbounded first count
near the symmetric unbinding point, with a single
physical qubit alphabet behind the effective model.
The conclusion concerns binding in the number-conserving
gas. It gives no count of gapless modes or microscopic
particle sectors.

The [circulation inequality](CIRCULATION.md) gives the
lower bound. For an explicit upper test put
$$
       B_c=\sum_j d_j^2+2\sum_j d_j d_{j+1}>0
$$
using the profile in (V). For **each** finite $N\ge2$,
$$
       2|\sigma| B_c\cot\frac{\pi}{2N}>h_c
                         \quad\Longrightarrow\quad E_N<N E_1 .
                                                                    \tag{AB}
$$
The constants are continuous at $k=0$ with positive
limits. In particular
$$
          \limsup_{k\to0}|\sigma| n_*(k)
                               \le \frac{\pi h}{4 B_1}.
$$
Condition (AB) is sufficient. No sharp threshold in
$N|\sigma|$ is assumed.

## An ordered wave with a phase on each tag

Fix $N$ and $k$ first, then let $\lambda\downarrow0$.
Write
$$
  z_i=\exp[-i\operatorname{sgn}(\sigma)(i-1/2)\pi/N],
   \qquad
  S_i=\operatorname{Re}\sum_{l=1}^i z_l
             =\frac{\sin(i\pi/N)}{2\sin(\pi/(2N))}.
$$
Thus $S_0=S_N=0$ and all intermediate partial sums
are positive. Use physical positions $x_1<\cdots<x_N$
with gaps at least two and $j_i=x_{i+1}-x_i-1$.
In the moving gauge take the wave
$$
   \Psi=\exp\!\left(\lambda\sum_i z_i x_i\right)
              \prod_i\omega_{j_i}\prod_i l(j_i+j_{i+1}),
$$
with the logarithmic cutoff of [(11)](CLUSTERS.md)
at inner radius $\lambda^{-1/4}$ and outer radius
$\lambda^{-1/2}$. Its modulus before the multipliers
is proportional to $\exp(-\lambda\sum_i S_i j_i)$.
Use the gap norm at fixed total momentum
$\lambda\sum_i\operatorname{Im}z_i$ relative to the
atomic gauge. Equivalently truncate the gaps, use a
long centre-of-mass packet and remove the truncations
for each fixed $\lambda$. In tagged insertion sums
one can choose the translation representative by a
fixed background particle, so no extra seam phase
enters the computation.

Normalize to unit gap norm. For the tagged gradient
residuals $z'$ of (W), and end amplitude sums $U_i$
of tag $i$, we have
$$
   z'_i=\lambda z_i\Psi+o(\lambda),\qquad
   \|\nabla z'_i\|=o(\lambda),\qquad
   U_i=2\lambda(S_{i-1}+S_i)+o(\lambda).
$$
The first estimate uses the direct sum norm with
the usual zero final edge. Here are the details.
The bare squared law has independent geometric gaps
with rates $2\lambda S_i$. At fixed $N$ one-gap
probabilities are $O(\lambda)$ per value and adjacent
sums have probability $O(s\lambda^2)$ at $s$.
Thus normalization changes by a relative $o(1)$.
Conditioning on a gap at shifted distance two, the
other multipliers tend to one in mean square after
dividing by its $\omega_2$, including the adjacent
cutoffs. This gives $U_i$, since each occupied end
corresponds to one geometric gap.

The cutoff differences have norm $o(\lambda)$ by
[(12)](CLUSTERS.md). After removing the two profiles
of a moving tag, its remaining wave has first difference
$\lambda z_i$ times that wave up to $o(\lambda)$ in
norm, by the exponential ratio. These differences
have squared norm $o(\lambda^2)$ under exponential
weight near either end by the single-gap estimate.
Telescoping and using the exact product difference as
in [(13),(14)](CLUSTERS.md#matching-the-completed-square)
therefore leaves the displayed residual. The geometric
tails and positive lower bound on $\omega_1$ in (W)
suffice for that calculation. Finite nonzero intervals
have parameter larger than $\lambda^{-1/4}$. The next
difference estimate follows since the first difference
of $\Psi$ itself has norm $O(\sqrt\lambda)$ by the
profile decomposition. The squared mass of the leading
residual on the first and last edges is $O(\lambda^3)$
by the same gap estimate. Consequently even the end
diagonal of $F_m$ makes no contribution at order
$\lambda^2$. By (W),
$$
                   \mathcal M_c[\Psi]
                        =h_c\lambda^2\sum_i|z_i|^2+o(\lambda^2).
$$
## Odd part and its sign

For the real wave $|\Psi|$ let $D_{l,i}$ be the summed
squared $l$-step difference in tag $i$, with zero
extension of each insertion interval. The positive
forward overlap at step $l$ is $1-D_{l,i}/2$. The
actual test has the additional phase increment
$p_i=\lambda\operatorname{Im} z_i$ per step. Thus
the odd form of (Y) has contribution
$$
  4\sin p_i\,(1-D_{1,i}/2)-2\sin(2p_i)\,(1-D_{2,i}/2)
          =2p_i(D_{2,i}-D_{1,i})+O(\lambda^3).
$$
For the modulus, the preceding residual argument uses
$\operatorname{Re} z_i$ and gives the same $U_i$.
Since the two-step difference is the sum of adjacent
first differences,
$$
     D_{2,i}-D_{1,i}=B_c U_i+o(\lambda).
$$
Indeed the squared first gradients contribute
$\|d\|_2^2 U_i$ to the difference. The cross terms
of adjacent gradients contribute
$2\sum d_j d_{j+1}$ times $U_i$. The overlap of
opposite ends is exponentially small, and a residual
of norm $O(\lambda)$ against a profile part of norm
$O(\sqrt\lambda)$ contributes $o(\lambda)$.
Zero extension includes both edges even for a
two-step move with forbidden endpoint.

It follows that
$$
 \begin{aligned}
 \mathcal I[\Psi]/\lambda^2
     &=4B_c\sum_i (S_{i-1}+S_i)\operatorname{Im} z_i+o(1)\\
     &=4B_c\sum_{i<j}\operatorname{Im}(\bar z_i z_j)+o(1)\\
     &=-2 B_c\operatorname{sgn}(\sigma)\,N\cot(\pi/(2N))+o(1).
 \end{aligned}
$$
The second equality uses $\operatorname{Re}\sum z_i=0$.
For the last one pair the differences $l$ and $N-l$
in $\sum_{l=1}^{N-1}(N-l)\sin(l\pi/N)$ and sum a
geometric series. Thus the total excess divided by
$N\lambda^2$ tends to
$h_c-2|\sigma|B_c\cot(\pi/(2N))$. This proves (AB)
and hence (AA). The trial length can depend arbitrarily
strongly on the chosen tilt and count.

## Open sets and actual binding

Choose a small nonzero $k$ so the no-binding range
from (Y) includes the desired finite count with strict
margin. Choose a larger finite count satisfying (AB)
strictly and fix a compact negative test. This test
stays negative in a neighbourhood by continuity.
On the side $H>h_c$ the lower comparisons for all
the desired smaller counts persist throughout that
neighbourhood, shrinking it if necessary. These are
open sets in the original hopping plane too. At
$(k,H)=(0,h)$ the derivatives of $u e^{i\theta}$
in $H,k$ are $1,ih$, respectively, so the coordinate
change is locally invertible.

At the smallest count with negative excess all proper
splits have bottoms summing to $N E_1$. Some momentum
fibre has a strict negative excess by the variational
principle. Its essential spectrum starts no lower than
the breakup threshold by the [gap localization
argument](CLUSTERS.md#bound-states-in-the-momentum-fibres).
That argument only uses bounded hop moduli and finite
range, and applies to the complex hopping here. Thus
there is a normalizable relative bound state. Neither
its preferred momentum nor the count optimizing binding
per particle is fixed by the minimal-count estimate.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
Run `OPENBLAS_NUM_THREADS=1 python3 first_cluster.py`
with NumPy and SciPy in a second. The [check](first_cluster.py)
compares the phase sum to its antisymmetric matrix
form and the cotangent, then compares the odd hopping
slope directly with the end-profile coefficient.
[Sample evaluations](first_cluster.txt) list sufficient
test counts from the formula, without certifying the
least count or the size of the small-angle neighbourhood.
