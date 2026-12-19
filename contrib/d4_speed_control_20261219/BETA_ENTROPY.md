# Physical interval entropy throughout a moving mass crossover

**[Proved, simultaneous limits.]** Use the physical model
and assumptions in [the thermal comparison](BETA_THERMAL.md),
including its variable relative wall detuning $\delta$.
Write $\eta=|\delta|$ and $\Delta=\lambda^2$ at physical $d=4$. Set $1/\eta=\infty$ at criticality.
Take compatible rings of $bJ$ sites and any one-site
translation-invariant physical density matrices of
energy within $J\lambda^2\varepsilon$ of the unrestricted
ground energy. As $\lambda\downarrow0$, $\ell,J\to\infty$
with
$$
  \ell\big(\sqrt{\varepsilon+\xi}+1/J\big)\to0,\qquad
                   \xi=\lambda+\lambda^{-2}/U,
$$
the interval entropy in natural units satisfies
$$
 S_{\rm phys}(b\ell)=\frac{N}{6}\log\ell+
       \frac16\log\min(\ell,1/\eta)+o(\log\ell).                    \tag{8}
$$
There is **no restriction on $\ell \eta$**. For unrestricted
Gibbs states one can replace $\sqrt\varepsilon$ by
$T_{\rm phys}/\lambda^2$. Translation-invariant compatible
thermodynamic ground and Gibbs limits can be taken first.

In particular the [eight-bit examples](BETA.md) give
coefficient $3/2$ at exact tuning on $12\ell$ physical
sites, for thermodynamic ground states with
$1\ll\ell\ll\lambda^{-1/2}$ and $U\ge\lambda^{-3}$.
For $\eta=\ell^{-s+o(1)}$ with $0\le s\le1$ the coefficient
is $4/3+s/6$. A fixed small nonzero detuning leaves
$4/3$. These are moving-scale statements. They do not
identify a microscopic CFT at fixed couplings.

## Covariance at the cone

Double the even Majorana state in each common twist as
in the [spin entropy proof](../small_marker_order_20261219/ENTROPY.md#coincident-crossings-and-entropy).
In the infinite doubled free sea, the alpha covariance
has $2N$ simple jumps as before. Denote the beta negative
projector by $P_\delta(k)$ on $[-\pi,\pi]$.

The [isolated soft pair](BETA_THERMAL.md#cone-and-integral)
has an analytic rank-two projector near $(k,\delta)=(0,0)$.
An analytic orthonormal basis is obtained by projecting
a basis at the origin and using the inverse square root
of its Gram matrix. In this frame the soft Hamiltonian
is traceless with eigenvalues $\pm h_\delta(k)$.
Its two-variable linear part $kA+\delta B$ squares to
$v^2(k^2+\delta^2)I$ by the cone formula. Thus at
$\delta=0$ the negative projector exchanges two
orthogonal lines at zero momentum. Their limits are
the two eigenspaces of $A$.

In the [block determinant calculation](../d8_microscopic_matching_20261207/FREE_ENTROPY.md#the-determinant-at-a-fixed-counting-angle)
the counting symbol $I+(e^{i\theta}-1)P_0$ and its
inverse are strictly accretive after opposite scalar
rotations for $|\theta|<\pi$. The two limiting projectors
commute. The jump ratio has eigenvalues $e^{i\theta}$
and $e^{-i\theta}$ on the pair and one elsewhere.
The sum of squared normalized logarithms is therefore
$2(\theta/(2\pi))^2$. These conditions give the
two-jump exponent by [Basor, Ehrhardt and Virtanen,
Corollary 2.4 and Remark 2.5](https://arxiv.org/pdf/2307.00825).
The rest of the fixed counting angle argument there
gives doubled beta entropy $(1/3+o(1))\log\ell$ at
zero detuning. The trace bound needed for this step
also follows below.

We will use the following uniform projector estimates
with $0<\eta\le\delta_0$, where variation uses any fixed
matrix norm,
$$
 \operatorname{Var} P_\delta\le C,\qquad
 \int\|P_\delta''\|\le C/\eta,\qquad
 \|\partial_k^j(P_\delta-P_0)(k)\|
        \le C \eta/|k|^{j+1}\quad (|k|\ge \eta,\ j=0,1).
$$
Indeed in the soft frame the projector is half of
identity minus half the soft matrix divided by
$h_\delta(k)$. The numerator is $O(\eta+|k|)$.
The bounds for derivatives of orders one and two
of the quotient in either variable are
$C/(\eta+|k|)$ and $C/(\eta+|k|)^2$ by the explicit
square root. Integrate the detuning derivative and
its mixed derivative for the last estimates. Then
use the bounded one-sided derivatives of $P_0$ and
integrate $C \eta/|k|^2$ outside $|k|\le \eta$ for the
variation bound. Inside, $C/\eta$ suffices. The hard
part and regions away from the cone are smooth
with uniform bounds. At $\eta=0$ the variation bound
includes the finite jump.

## Comparing two cuts in trace norm

Here is a uniform free-sea estimate. Write $E_\ell$
for projection on an interval of $\ell$ cells,
$K_{\delta,\ell}=E_\ell P_\delta(1-E_\ell)$ for the
crossing block in position space, and $S^{(2)}_\delta$
for doubled beta von Neumann entropy. For $\ell\ge4$,
put $R=\lfloor\min(\ell/2,1/\eta)\rfloor$. Then
$$
 \|K_{\delta,\ell}\|_1\le C\log(2+R),\qquad
      S^{(2)}_\delta(\ell)=S^{(2)}_0(2R)+O(1).                   \tag{9}
$$
The constants are independent of length and detuning.

For each exterior half-line let $a$ be the distance
from the adjacent interior endpoint, $0\le a<\ell$,
and $b'\ge0$ the distance outside from the first
exterior site. The kernel uses Fourier coefficients
at $\pm(a+b'+1)$. On any rectangle with side counts
$A',B'$ and minimum $a+b'+1$ at least $q$, the
trace norm is bounded by
$$
       C\sqrt{A'B'}\,q^{-j}\int\|D^j P_\delta\|,\qquad j=0,1,2.
$$
For $j=1$ use the variation measure, and use $j=2$
only at $\eta>0$. Integrate by parts on the circle.
Each Fourier phase separates into two unit-modulus
vectors. For $j\ge1$ integrate the separable
exponential representation of $(a+b'+1)^{-j}$
with weight $t^{j-1}/(j-1)!$ on $t>0$.
The two vector norms contribute at most
$\sqrt{A'B'}e^{-qt}$ including the extra unit of
distance. This proves the bound, also for piecewise
symbols with endpoint atoms in their first derivative.

Keep just the square $0\le a,b'<R$ on each side.
The rest splits into shells
$Q\le\max(a,b')<2Q$, $Q=R,2R,\ldots$, each a union
of at most two rectangles. If $R=\lfloor\ell/2\rfloor$
use $j=1$ to bound each shell by
$C\min(1,\sqrt{\ell/Q})$. If $R=\lfloor1/\eta\rfloor$
use $j=2$ to get $C/(\eta Q)$. Either tail sums to $O(1)$.
Inside the square, dyadic shells starting at one
cost $O(1)$ each by variation, with a bounded corner
entry. This proves the first assertion of (9).
On these same squares the critical and detuned kernels
differ by $O(1)$ in trace norm **in total**. For $\eta>0$
split the projector difference on each shell of scale
$Q<R$ into $|k|\le1/Q$ and its complement. Use $j=0$
and the integral of $C\min(1,\eta/|k|)$ on the first
part. Use $j=1$ and the bound $C \eta Q$ for variation
on the second, including the two cutoff jumps.
Together these cost at most
$$
                  C Q \eta\big(1+\log(1/(Q\eta))\big).
$$
The dyadic sum up to $Q\le1/\eta$ is bounded. At $\eta=0$
the comparison is exact. These critical squares use
disjoint interior and exterior indices and agree after
relabelling with those of the critical interval of
length $2R$. Its omitted tails cost $O(1)$ as well.

For clarity, the entropy is the sum over singular
values $s$ of $K$ of
$$
                  H(s)=h_2((1-\sqrt{1-4s^2})/2),
$$
since $KK^*=EPE-(EPE)^2$ on the interval. This
function is Lipschitz on $[0,1/2]$, with derivative
tending to zero at zero and a finite limit at $1/2$.
All kept squares are disjoint compressions with norm
at most $1/2$. Pad with singular values zero. The
sum of absolute singular-value changes is at most
the trace norm of the change, by the Hermitian
eigenvalue inequality on the off-diagonal dilation.
Equivalently split the Hermitian difference into its
positive and negative parts and apply ordered
eigenvalue monotonicity through the common upper
matrix. Finite truncations suffice since the interior
is finite. This proves (9).

## From the moving sea to physical intervals

Equation (9) gives doubled beta entropy
$\frac13\log\min(\ell,1/\eta)+o(\log\ell)$, also when
$R$ stays bounded. The fixed alpha block adds
$(N/3+o(1))\log\ell$ and its crossing trace norm is
$O(\log\ell)$. We verify the uniformity needed to
pass to the actual states.

* By the [local comparison](BETA_THERMAL.md#local-comparison-with-a-moving-high-wall)
  use the [physical sample construction](../d4_crossings_20261219/TWO_LIMITS.md#interval-entropy-in-the-physical-frame)
  with all spins retained. In particular, with
  $\zeta=\varepsilon+\xi$ the uncovered density is
  $O(\Delta\zeta)$ and the translation and parity
  averaged spin sample has energy excess at most
  $CJ\zeta$ for $X_\delta$. The physical entropy
  differs from that of $\ell-1$ sampled cells by
  $O(1)+o(1)$, since $\ell^2\lambda\to0$ and
  $\ell^2\zeta\to0$.
* The [finite ring bounds](BETA_THERMAL.md#uniform-finite-ring-estimates)
  give a uniform $O(1/J)$ sea correction and
  $C(1+Jx)$ modes within $x$ of zero. Use
  $x=\sqrt\zeta+1/J$ for the low modes and the
  energy estimate for the rest. The resulting
  parity-weighted doubled excitation density is
  $O(x)$. Exact zero modes may use either occupation.
  For Gibbs states the [finite trace bound at twice
  the temperature](../d4_crossings_20261219/ENTROPY.md#the-reference-entropy)
  gives $\varepsilon=O(\xi+(T_{\rm phys}/\Delta)^2+J^{-2})$.
* In each common twist the [restricted covariance
  argument, steps 2 and 3](../d8_scaling_20261218/ENTROPY.md#step-2-the-restricted-free-covariance)
  uses bounded variation for the grid error
  $O(\ell/J)$ in trace norm. Our bounds are uniform.
  The crossing trace norm bound gives $O_\gamma(\log\ell)$
  modes with both reference occupations above a fixed
  $\gamma>0$. On their normalized particle and hole
  spans the weighted excitation probability is
  $O(\ell x/\gamma)=o(1)$. Entropy continuity costs
  $o(\log\ell)$ there. The remaining modes cost
  $o_\gamma(1)\log\ell+o(\log\ell)$ as $\gamma\downarrow0$
  by the minority-occupation estimate in step 3.
  This argument compares to each **moving** sea,
  so it requires no bound on the total number of
  excitations relative to the critical sea.

Dividing by two, allowing bounded entropy for the parity
mixture, proves (8). Finite-interval continuity permits
taking the stated thermodynamic limits first.

Codex GPT-6, 2026-12-19. No independent review.
