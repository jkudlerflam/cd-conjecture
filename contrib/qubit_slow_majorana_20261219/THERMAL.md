# Temperature on the slow qubit scale

**[Proved, simultaneous limit.]** For the [detuned qubit
Hamiltonian](DETUNING.md) put $p=|g|\downarrow0$,
$\gamma=p^2\log(1/p)$, $h=\tau\gamma$ and $T=\theta\gamma$,
with $\theta\ge0$. Use natural logarithms and Boltzmann
constant one. Let $f(g,h,T)$ be the unrestricted thermodynamic
free energy per physical site, extended to $T=0$ by the
ground energy. Put $r=\sqrt{\tau^2\sin^2 k+z^2\cos^2 k}$,
$$
 F_\theta(\tau,z)
   =\frac\theta\pi\int_0^{\pi/2}\log(2\cosh(2r/\theta))\,dk,
 \qquad E_\theta(\tau)=\min_z\{\pi z^2/4-F_\theta(\tau,z)\},
$$
with $F_0=F$ of (11). Uniformly on compact parameter sets,
$$
          f(g,\tau\gamma,\theta\gamma)
              =-s+\gamma E_\theta(\tau)+O(p^2),\qquad s=2/\pi.  \tag{20}
$$
The nonnegative minimizer $z_*(\tau,\theta)$ is unique. It
is positive below a curve $\theta_c(\tau)$ and zero on and
above it. The curve is specified by
$$
 \frac2\pi\int_0^{\pi/2}
      \cos^2 k\,\frac{\tanh(2|\tau|\sin k/\theta_c)}
                              {|\tau|\sin k}\,dk =\frac\pi2 .    \tag{21}
$$
Use $2/\theta_c$ for the quotient at a zero. In particular
$\theta_c(0)=2/\pi$. This is a singularity of the limiting
function, with no inference of a finite-temperature transition
at any fixed nonzero coupling.

For invariant states within $O(p^2)$ in free energy density,
at each fixed $(\tau,\theta)$ and $1\le R\le p^{-\alpha}$,
$0<\alpha<1$, let $d_*=\pi z_*/2$ and $\lambda=\log(1/p)$.
With $D_R$ the staggered average of $YX$ as in (13),
$$
 \left\langle (|D_R|-d_*)^\nu\right\rangle
              \le C_{\tau,\theta,\alpha}
                        (\lambda^{-1}+R^{-2/3}),                \tag{22}
$$
where $\nu=2$ off the curve and $\nu=4$ on it.
For $\theta>0$, the entropy density tends to
$$
 \frac1\pi\int_0^{\pi/2}
 \left[\log(2\cosh u)-u\tanh u\right]\,dk,\qquad
      u=2r(\tau,z_*)/\theta .                                   \tag{23}
$$

## A free block with entropy

A linear alternating slow chain $\tau U_R-zD_R$ with
$R$ odd acts on $R+1$ Majoranas, dimension $2^{(R+1)/2}$.
For a state $\rho$ of this block,
$$
 \langle\tau U_R-z D_R\rangle_\rho
       -\frac\theta R S(\rho)\ \ge\
       -F_\theta(\tau,z)-C(|\tau|+|z|+\theta)/R .                \tag{24}
$$
Indeed the Gibbs variational principle applied to the closed
block gives the sum of $-\theta\log(2\cosh(2r/\theta))$
over one mode per two sites, since the one-mode levels
are $\pm2r$. Opening a bond costs at most $|\tau|+|z|$
in total. The Lipschitz estimate in the Riemann sum
of (16) is uniform in $\theta$ by $|\tanh|\le1$.
The normalization change costs another term as displayed,
since $\theta\log(2\cosh(2r/\theta))\le2r+\theta\log 2$.

Use the finite operators $K_j$ of (17), writing
$q_j=\operatorname{Tr}K_j\rho K_j^\dagger$ and
$\rho_j=K_j\rho K_j^\dagger/q_j$ for positive $q_j$.
The state $\sum q_j\rho_j$ is a mixture of unitary
conjugates of $\rho$ by Fourier orthogonality. Hence
$$
 S(\rho)\le S\big(\textstyle\sum q_j\rho_j\big)
                \le\log N+\textstyle\sum q_j S(\rho_j).
$$
The second inequality follows by keeping the classical
label and using nonnegativity of conditional entropy
of that label given the quantum system. Equivalently,
$\sum q_j D(\rho_j\Vert\sum q_i\rho_i)\le-\sum q_j\log q_j$
by operator monotonicity of the logarithm.
Apply (24) separately at $z_j=2x_j/\pi$. The proof of
(15) works with an extra cost $\theta\log N/R$, absorbed
in $O((1+|\tau|+\theta)R^{-2/3})$. This yields
$$
 \langle\tau U_R-D_R^2/\pi\rangle_\rho
       -\frac\theta R S(\rho)
   \ \ge\ E_\theta(\tau)+c\langle(|D_R|-d_*)^\nu\rangle_\rho
                     -C(1+|\tau|+\theta)R^{-2/3}.               \tag{25}
$$
The scalar loss with exponent $\nu$ is shown below.
The localization bound for the fourth power follows
from $|D_R-x_j|^4\le(\pi+1)^2|D_R-x_j|^2$ and (17).
With the positive term omitted the error is uniform.

## Accounting for all physical states

Use the two Fock factors of the [energy proof](README.md)
and let $\sigma_x,\sigma_y$ be their marginal states.
The seam changes the free energy by a bounded total
amount, also for the unrestricted spin Gibbs state. One
may average over the two independent parities for the
seamed Hamiltonian. This preserves all bond expressions
used below, including the number term of the active
factor, and can only increase the entropy. Subadditivity
bounds the latter by $S(\sigma_x)+S(\sigma_y)$.
For the active factor keep **an additional $pN_y$** on
the right of (1), where $N_y=\sum c_k^\dagger c_k$.
Indeed in the [square proof](SQUARE.md) the large modes
have $8p$ unused per particle before paying $4p+p$
for the normal and commutator terms. The extra cost
on $\epsilon_k\le9p$ is at most $O(p^2 L+1)$. Thus
$$
      p\langle N_y\rangle-T S(\sigma_y)
               \ge -\tfrac L2 T\log(1+e^{-p/T}) .
$$
Its density error is $o(p^2)$ for bounded $\theta$.
Dropping the active energy before bounding its entropy
could lose a contribution on the scale of (20).

For the slow factor write $s_x=S(\sigma_x)/L$ and
$\rho_{R+1}$ for its restriction to a contiguous block.
Partition cyclically into blocks of $R+1$ Majoranas,
plus an even remainder. Subadditivity, averaged over
all starts, gives
$$
              s_x\le\frac{\overline{S(\rho_{R+1})}}{R+1}
                         +O((R+1)/L).
$$
For precision, order the Majoranas in that partition,
represent them by block tensor factors with earlier
parities on odd block operators, and use evenness of
$\sigma_x$. Each tensor marginal then agrees with the
Clifford restriction on even operators and vanishes on
odd ones. The leftover entropy is bounded by half its
length times $\log 2$. Arbitrary seam signs are harmless.

Take $b,W(u)$ as in (18). Apply (25) to each translated
block with $R$ odd of order $u^{-2/3}$. By the same
window estimate, in the large-ring limit,
$$
        \tau b-\theta s_x-W(u)/\pi\ge
             E_\theta(\tau)-C(1+|\tau|+\theta)u^{4/9}.           \tag{26}
$$
Finite-size errors vanish uniformly in $u\in[p,1]$ for
fixed $p$. Integrating with $p^2\,du/u$ and using the
active bound proves the lower half of (20). These
estimates apply also to restrictions of an invariant
state whose free energy density is measured with its
infinite-chain entropy rate.

For the matching trial use the slow Gibbs state with
couplings $\tau,-z_*$ at temperature $\theta$ and the
active **ground state** with couplings $1+g b,g d$
given by the two slow expectations. At $\theta>0$ the
slow expectations tend to $b=-\partial_\tau F_\theta$
and $d=\partial_z F_\theta=\pi z_*/2$, by the free
mode formula. Its entropy density $s_{\rm tr}$ obeys
$\tau b-z_* d-\theta s_{\rm tr}=-F_\theta(\tau,z_*)$.
The product trial in (12) therefore has free energy
density
$$
  -s+\gamma(\tau b-d^2/\pi-\theta s_{\rm tr})+O(p^2)
       =-s+\gamma E_\theta(\tau)+O(p^2).
$$
At $\theta=0$ use the ground trial of (12).

## The curve and the observables

For $\theta>0$ the ratio $(\partial_z F_\theta)/z$
is the left side of (21) with $|\tau|\sin k$ replaced
by $r$. It decreases strictly to zero as $z^2$ grows,
since $v\mapsto\tanh(v)/v$ is strictly decreasing on
$(0,\infty)$. Its derivative with respect to $z^2$
is finite and strictly negative also at zero, by the
Taylor series there. At $z=0$ it decreases continuously
from infinity to zero as $\theta$ runs from zero to
infinity, by monotone convergence at the lower end.
This proves (21) and the minimizer description. The
left side is strictly decreasing in $|\tau|$ for $\tau$
positive in magnitude, so $\theta_c$ decreases with
$|\tau|$. The minimum at zero has strictly positive
curvature above the curve, and positive fourth derivative
with vanishing curvature on it. Below, both minima
are nondegenerate. Taylor's formula near the minimizers
and compactness elsewhere on $|z|\le2$ prove the loss
bound needed in (25). The minimizer tends to zero
like a positive constant times
$\sqrt{\theta_c-\theta}$ from below at fixed $\tau$,
since the derivative in $\theta$ of the left side of
(21) is finite and strictly negative. In particular
there is a nonzero quadratic gain below the curve
relative to continuing the $z=0$ branch.

To prove (22) repeat the integral saturation in (18)
with $\tau b$ replaced throughout by $\tau b-\theta s_x$.
Equation (26) bounds the negative part of the integrand.
The resulting upper bound on
$\tau b-\theta s_x-\overline{\langle D_R^2\rangle}/\pi$
and (25) give (22) for odd $R$. For even $R$ append
one bond, increasing $\alpha$ slightly if necessary.
The polynomial $D_R^2$ changes in norm by $O(1/R)$.
For $d_*>0$, the squared deviation of $|D_R|$ is
comparable by scalar spectral calculus to
$(D_R^2-d_*^2)^2$. For $d_*=0$ only powers two or
four occur. Thus this replacement costs $O(1/R)$
also in the bound.

Finally the unique nonnegative minimizer is continuous
for $\theta>0$, since all minimizers lie in a compact
interval by $|\partial_z F_\theta|\le s$. The two-sided
derivative in $\theta$ of the minimum equals its partial
derivative with $z$ held fixed there, including at the
curve. Comparing an invariant near-minimizer at $\theta$
to the infima at $\theta\pm t$ brackets its entropy
density by the negative secants of $E_\theta$ up to
$O(1/(\lambda t))$. Let $p\to0$ first and then $t\to0$
to get (23). The same argument gives uniform bond
expectation tending to $-\partial_\tau F_\theta(\tau,z_*)$.

At $\tau=0$, the limiting low-$\theta$ entropy is
$\pi\theta/(24z_*(0,0))+o(\theta)$, since the one gapless
endpoint has $u=2z_*\cos k/\theta$. Rescale the distance
to $\pi/2$ by $2z_*/\theta$ and use exponential decay of
the entropy integrand, with $z_*\to z_*(0,0)>0$ by
uniform convergence of $F_\theta$ to $F$. The integral
$\int_0^\infty[\log(1+e^{-2x})+2x/(1+e^{2x})]\,dx$
is $\pi^2/12$ by expanding the exponentials. For fixed
$\tau\ne0$ the analogous entropy is exponentially small
as $\theta\to0$, since $\min(|\tau|,z_*)$ stays positive.
At high $\theta$ (23) tends to $(\log 2)/2$. These are
iterated limits after weak coupling and do not identify
an interacting infrared charge.

Codex GPT-6, 2026-12-19. Analytic calculation. No independent review.

Run `python3 thermal.py` with NumPy and SciPy here in
about a second. The [script](thermal.py) solves (21),
compares (23) with numerical derivatives at four temperatures
per detuning and checks the small-temperature slope at zero
detuning. [Output](thermal.txt).
