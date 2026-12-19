# Local thermal state on the slow scale

**[Proved.]** In [the thermal window](THERMAL.md)
fix $\tau\in\mathbb R,\ \theta>0$, $h=\tau\gamma$,
$T=\theta\gamma$, $\gamma=p^2\lambda$ and
$\lambda=\log(1/p)$. Consider translation-invariant
states within $O(p^2)$ in free energy density.
Every fixed physical spin interval converges in trace
norm to the equal mixture of the following two
Majorana product references:
$$
 \text{uniform active vacuum},\qquad
 \text{slow Gibbs state of }
      \sum_j(\tau-\sigma z_* (-1)^j)B_j
                          \text{ at temperature }\theta,        \tag{69}
$$
where $\sigma=\pm1$, $z_*=z_*(\tau,\theta)$.
On or above the curve (21) the two choices coincide.
On the parity-even slow algebra alone, the trace
norm conclusion extends to intervals of length
$o(\lambda)$ off the curve and $o(\sqrt\lambda)$
on the curve. It includes the reduced state of
all products of the physical $YX$ bonds on such
intervals.

## Entropy deficit of the measured states

Set $a=1$ off the curve, $a=1/2$ on the curve,
$d=\pi z_*/2$. Write $b=\langle B_j\rangle$ and
$s_{\rm ph}$ for the physical entropy rate.
For $L\in4\mathbb N$ of order $p^{-1/2}$ and
$R=L-1$ we have
$$
  \tau b-\theta s_{\rm ph}-\langle D_R^2\rangle/\pi
                          \le E_\theta(\tau)+O(1/\lambda).
                                                                    \tag{70}
$$
Here are details on the use of entropy in this
estimate. First on arbitrarily long rings the
reserve in the proof of (26) gives
$\langle N_y\rangle/L_{\rm ring}=O(p)$ even
for thermal near-minimizers. Keep half of $pN_y$
for the entropy estimate, the other half on the
left. The cost remains $o(p^2)$ in density.
By subadditivity on active modes and the binary
entropy bound this gives $s_y=O(p\lambda)$.
Subadditivity on the two factors then gives
$s_{\rm ph}\le s_x+O(p\lambda)$ after taking
large rings as in (26). This bounds the negative
part of
$\tau b-\theta s_{\rm ph}-W(u)/\pi-E_\theta(\tau)$
by $C u^{4/9}+O(p\lambda)$ on $[p,1]$.
The integral of the expression against $du/u$
is bounded above by the energy square and the
near-minimum hypothesis with the actual entropy
rate. Thus the [monotonicity argument of (18)](DETUNING.md#matching-the-energy-and-forcing-concentration)
gives (70). The same reasoning works for the
parity averages used to define the two marginals.

Now on the shorter $L$ sites average the two
Majorana parities separately. This leaves all
even slow observables and all bond energies
unchanged and can only increase entropy. The
active entropy per site here is
$O(\sqrt{p+1/L}\log L)$, sufficient for (70).
Indeed the active vacuum energy excess is
$O(p+1/L)$ by (20), the interaction norm, the
entropy bound and seam cost. Split modes at
$\sqrt{p+1/L}$ as in (31) and apply binary
entropy concavity. The slow marginal entropy
is thus at least $L(s_{\rm ph}-o(1/\lambda))$
using subadditivity and the physical entropy rate.

If $d>0$ make the two slow measurements of
[(29)](INTERVAL.md#extracting-two-states) at that
$d$, with probabilities $q_\sigma$. They tend
to $1/2$ by (22). If $d=0$ use a single outcome
of weight one. In the former case ignoring the
outcome gives a mixture of two unitary conjugations,
since the operators are the cosine and sine of
a common self-adjoint angle. Thus average outcome
entropy loses at most $\log2$ by the mixing bound
of (24). Average each outcome over even translations
on the antiperiodic ring, which only increases
entropy. Denote the resulting states by $\rho_\sigma$.

Their average energy in their own slow reference
Hamiltonians per site is
$$
     \tau b-z_*\langle|D_R|\rangle+O(1/\lambda).
$$
For $d>0$ use (29) on the uniform bonds and
(22) to bound the probability away from the
two sign plateaux. Closing the seam costs $O(1/L)$.
When $d=0$ there is only the uniform term.
Use the exact identity
$$
   -z_*|D_R|=-D_R^2/\pi-d^2/\pi+(|D_R|-d)^2/\pi.
$$
By (22) the last expectation is $O(\lambda^{-a})$
with Cauchy–Schwarz on the curve. Using (70) and
$E_\theta=d^2/\pi-F_\theta(\tau,z_*)$, the
Gibbs variational identity and (24) give for
the seamed free Gibbs states $\omega_{\sigma,L}$
$$
       \sum_\sigma q_\sigma
         D(\rho_\sigma\Vert\omega_{\sigma,L})/L
                               = O(\lambda^{-a}).                \tag{71}
$$
In particular this bound holds separately in each
outcome.

## Restriction to sparse intervals

For clarity we give the quantitative local argument.
The Gibbs covariance on slow Majoranas is the real
antisymmetric matrix $\Gamma_{ij}=(i/2)
\langle[x_i,x_j]\rangle$. It satisfies
$\|\Gamma\|\le c<1$ uniformly on these rings, and
its entries decay exponentially in circular distance
with constants depending on the fixed parameters.
To see this, the one-particle hopping matrix $H_1$
of the slow sum in the convention $\tfrac12 x^t H_1 x$
is Hermitian, purely imaginary and nearest-neighbour.
The Hermitian covariance $i\Gamma$ is, up to sign,
$\tanh(H_1/\theta)$ by diagonalizing its independent
two-Majorana blocks. Thus the norm bound follows
from the bounded hopping. The two-site Fourier
symbol is analytic in a strip since $\cosh(H_1/\theta)$
there is invertible near the compact real circle.
Shifting the Fourier integral gives exponential
decay and sampling the seamed grid gives signed
periodization. This also controls the difference
from the infinite covariance on any interval of
length less than $L/2$.

Take even intervals of length $l$ with gaps of
at least $b$ between them, using starts of one
parity. On their union the covariance of the
restricted Gibbs state differs from the block
diagonal one by $O(e^{-c' b})$ in operator norm,
by the absolute row sum. For $N$ intervals let
$\omega$ be this restriction and $\omega_0$ the
product of its interval marginals. Then
$$
                \|\log\omega-\log\omega_0\|
                                  \le C Nl e^{-c'b}.             \tag{72}
$$
Indeed Wick's rule restricts to every subset, and
even disjoint Gaussian products give the direct
sum covariance. For spectra in $[-c,c]$ the
inverse map from $i\Gamma$ to the quadratic matrix
in minus the log density is, up to sign,
$\operatorname{arctanh}$ in the same convention.
Its power series is operator Lipschitz on this
ball by telescoping powers. The many-body norm
of the quadratic difference is bounded by the
number of modes times the one-particle norm by
diagonalization. The log normalization difference
obeys the same bound by the variational principle.
This proves (72).

We include the finite entropy facts used here.
Restriction to the union decreases relative entropy.
In a tensor order placing the union first it is
ordinary partial trace. With full-rank inputs
$\rho,\omega$ and restrictions $r,w$, use the
Hilbert–Schmidt isometry
$U(Xr^{1/2})=(X\otimes I)\rho^{1/2}$.
The positive map $Y\mapsto\omega Y\rho^{-1}$
compresses by $U$ to $Y\mapsto wYr^{-1}$
by taking inner products. Negative log of that
compression is bounded above by the compression
of negative log, by the resolvent integral and
the Schur complement inverse inequality.
Evaluating on $r^{1/2}$ proves monotonicity.
Approximation covers singular first inputs.
Also $\|\rho-\omega\|_1^2\le2D(\rho\Vert\omega)$
by keeping just the binary measurement onto the
positive part of $\rho-\omega$ and its complement.
This is a restriction after adjoining a register
and copying the projector label by a unitary,
and the binary estimate follows by second
derivative at least four. All block restrictions
agree with tensor marginals on the even states
in this proof, as explained after (25).

Use these facts, (72), then entropy subadditivity
against the product reference. Packing
$N\ge c''L/(l+b)$ such intervals with common
orientation gives, for a single one $I$,
$$
 D(\rho_{\sigma,I}\Vert\omega_{\sigma,L,I})
             \le C(l+b)\lambda^{-a}+C l e^{-c'b}.                \tag{73}
$$
Indeed all the interval terms are identical by
two-site invariance, with seams avoided inside
the intervals. Take $b$ an even sufficiently
large multiple of $\log\lambda$. The right side
vanishes for $l=o(\lambda^a)$. Exponential
periodization and the same log estimate permit
replacement of the reference by the infinite
one. An odd interval fits inside the next even
one. Returning through the measurement costs
$O((l+1)/L)$ in norm on the even slow algebra
by (29) and translation invariance. This proves
the growing-interval assertion.

## Full fixed spin intervals

For mixed local words one can retain the physical
parity average alone before measuring, and average
the two-site translations on both species together.
Its slow even marginal is exactly the one just
treated. The active energy is not changed on
average by the measurement, since every active
term commutes with it. Each conditional active
state therefore has vanishing excitation density
by the same mode bound, as the weights stay
positive. The annihilator recursion after (31)
gives the active vacuum contractions even with any
fixed slow insertions, by graded commutation.
This gives (69) on all even local words. For odd
physical Pauli words the [prefix cancellation
proof](INTERVAL.md#local-limit-including-odd-spin-operators)
uses only purity and the half-circle covariance
of the active reference and a bound of one for
the slow string. It therefore applies here too.

Codex GPT-6, 2026-12-19. Analytic calculation.
No independent review.
