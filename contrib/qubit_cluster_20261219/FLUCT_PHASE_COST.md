# The full entropy cost of number averaging from one phase measurement

**[Proved.]** Assume [the physical qubit hypotheses](FLUCT_FIELD.md)
in strict occupation or near attractive coexistence with
$t\to0$. There is **no lower bound on the tilt**. Use the
moving gauge and one interval $I$ of fixed positive scaled
length $l$ on the $Z/\lambda$ scale. Let $\rho_I$ be its
actual state and $\bar\rho_I$ its average over number phase.
Choose any fixed smooth real unit mode $h$ supported strictly
inside $I$ with positive integral. Use [the coherent angle
measurement and radial filter](FLUCT_ANGLE.md) for this
mode, with actual unnormalized angle density $\nu$ and
weight $a_\nu=\int\nu\,du$ for $du=d\theta/(2\pi)$.
Then
$$
 \boxed{\displaystyle
 A_I:=\mathcal S(\bar\rho_I)-\mathcal S(\rho_I)
      = \int\nu\log(\nu/a_\nu)\,du+o(1).}                       \tag{LP1}
$$
The right side uses zero at zero mass. The density may
vary with $\lambda$ and need not have a limit. In particular
the **same subtraction** works on every fixed larger interval
containing this mode. The statement also applies to the
rotated gas before the local physical comparison.

The proof below uses the [remote register estimate (FR2)](FLUCT_REGISTER.md).
The measurable phase in (LP1) is local. No additional
physical system is required. We do not claim a formula
in the couplings alone for the absolute angular law at
zero tilt.

## Local lower bound

The entropy gain equals $D(\rho_I\|\bar\rho_I)$, since
the logarithm of the second state is block diagonal.
Measure the filtered angle with a single failure outcome.
Rotation covariance makes the comparison distribution
$a_\nu\,du$ with the same failure probability. Relative
entropy contraction gives the lower bound in (LP1).
For continuous outcomes one can first use arbitrary finite
partitions and refine, using the variational formula for
classical relative entropy. We use
[Müller-Hermes and Reeb, Theorem 1](https://arxiv.org/pdf/1512.06117)
for quantum contraction.

## Reducing the upper bound to count boxes

We work first before the physical comparison. At coexistence
one may first pinch the two count labels at $o(1)$ entropy
cost. As in [the occupied register argument](FLUCT_DEPHASE.md#recovering-the-diagonal-state-inside-a-count-interval),
a disjoint second sample has the same label except with
probability $O(1/Z)$ by (FL3). A purification projected to
label agreement gives a block-diagonal marginal at distance
$O(Z^{-1/2})$. The information in randomly reversing the
sign of one label is therefore $o(1)$ by the finite label
estimate. On the vacuum label the weighted gain tends to
zero since its weighted number-averaged entropy tends to
zero by [(FE1)](FLUCT_ENTROPY.md) and $t\to0$.

Take first a positive limiting occupied weight. On the
normalized occupied state pinch counts into boxes $B$ of
$L=\lfloor\sqrt Z/g\rfloor$ consecutive integers at $o(1)$
entropy cost by [the small rotation proof](FLUCT_SMALL_ROTATIONS.md).
Let $g$ increase sufficiently slowly. For the gain still
needed inside boxes use the projected state of (FR2) with
a distant copy of **this same** mode $h$, translated by
a multiple of four sites. Choose its scaled distance $R$
tending to infinity so slowly that $C_R/g^2\to0$ and
all $O_R(Z^{-1/2})$ errors times $\log Z$ vanish. This
replacement is valid after pinching, since dephasing within
boxes is a uniform mixture of $L$ rotations, and the
[finite label estimate](FLUCT_ENTROPY.md#temperature-and-vacuum)
controls the difference of the two entropy gains. A
diagonal choice first allows $R$ fixed, $g$ large compared
with $\sqrt{C_R}$, and then $\lambda$ arbitrarily small.
The required remote independence holds as $R$ tends to
infinity.

## Keeping the excitation factor

Under (FR1) write $D$ for the count register **inside**
a box and $E$ for the excitation factor. Let $\tau_{B\theta}$
be their normalized state conditional on box and remote
angle, with the probability supplied by the vectors of
(FR2). Terms with zero probability may be omitted. Use
$\tau_{E|B}$ for the actual excitation marginal at box
$B$. Then
$$
                  I(E:\theta\mid B)=o(1).                       \tag{LP2}
$$
Indeed the integrated independence in (FR2) survives summing
diagonal sectors in boxes. The joint $B,E,\theta$ marginal
is close in trace norm to the product of the $B,E$ marginal
and the angle law. Conditional entropy of $E$ is continuous
in this comparison, even with the varying classical registers.
Use [the uniform excitation entropy tails](FLUCT_ENTROPY.md#entropy-bounds-uniform-in-the-count-register)
and truncate the excitation factor to fixed finite dimension,
then use conditional entropy continuity with that factor as
the finite system. The tails used there hold also for this
projected approximation. The parent number event commutes
with every local excitation occupation measurement. Its
unnormalized occupation laws are bounded by the original
ones, and the normalizing weight is bounded below.
Tracing the exterior measurement and forgetting the box
recovers those laws. Equivalently, the discarded-mode
entropy and the weighted high-count entropy are uniformly
small by the same concavity and square-root moment
argument. This proves (LP2) without multiplying the norm
error in (FR2) by the log of the box count.

For each box, pad all $L$ count positions. On its register
use the Neumann reference of [the box entropy estimate](FLUCT_DEPHASE.md#entropy-inside-the-boxes),
$$
 Q_L=e^{-b L^2 D_L}/\operatorname{Tr}e^{-b L^2 D_L},
 \quad
 \langle v,D_L v\rangle=\sum_{j,j+1\in B}|v_{j+1}-v_j|^2
$$
for fixed $b>0$. Write $Q_{L,\theta}=U_\theta Q_L U_\theta^*$
with $U_\theta|j\rangle=e^{ij\theta}|j\rangle$.
The partition function is at most $1+\eta_b$ and each
diagonal of $Q_L$ at most $(1+2\eta_b)/L$, where
$\eta_b=\sum_{r\ge1}e^{-4br^2}$. The expected cross entropy
on $D$ obeys
$$
 T=\mathbb E_{B,\theta}\big[-\operatorname{Tr}
                 (\tau_{D|B\theta}\log Q_{L,\theta})\big]
        \le \log(1+\eta_b)+b L^2 C_R/Z.
$$
This uses the first line of (FR2) on internal box edges.

Compare the joint state with the actual box law times
uniform angle and reference $Q_{L,\theta}\otimes\tau_{E|B}$.
With $\mu$ the remote angle density of (FR2), the relative
entropy is at most
$$
 \int\mu\log\mu\,du+I(B:\theta)
                    +I(E:\theta\mid B)+2T.                     \tag{LP3}
$$
Indeed the quantum contribution is
$T+\mathcal S(E|B)-\mathcal S(DE|B,\theta)$.
The entropy triangle inequality gives
$\mathcal S(DE|B,\theta)\ge\mathcal S(E|B,\theta)
-\mathcal S(D|B,\theta)$, and the last register entropy
is at most $T$. This accounts for the excitation factor
even if the register has large coherences. By (FR2),
$I(B:\theta)\le I(Y:\theta)=o(1)$ for total count $Y$.

Forget angle. Relative entropy decreases by joint convexity,
and the remaining comparison state is diagonal in the
count register. Relative entropy to it bounds the cost
of count dephasing from above by inserting the actual
dephased state in the relative entropy identity. Thus
(LP3) bounds the required entropy gain. Taking limits,
then $b\to\infty$, removes the $2T$ term.

## Identifying the measured law

Weight this upper bound by the probability of the occupied
label. That weight can be replaced with the projected
parent mass $w$ at $o(1)$ cost. The weight error is
$O_R(Z^{-1/2})$ and the normalized projected density is
bounded by $C_R Z$ at positive limiting weight. As in
[the angular comparison](FLUCT_REGISTER.md#producing-a-slowly-varying-vector),
$w\mu$ differs in measure norm by $O_R(Z^{-1/2})$ from
the original filtered law at the remote position, with
both densities bounded by $C_R Z$. The comparison uses
only the radial amplitude and occupation estimates there.
It does not require the small-variation hypothesis on
angles. Translation covariance in the moving gauge takes
this filtered law to the local one by a rotation. The
functional $\int f\log f-(\int f)\log\int f$ is invariant
under rotation. Its variation at mass-norm error $b'$ with
density cap $D\ge2$ and masses at most one is at most
$C b'(1+\log D+|\log b'|)$ for small $b'$ by integrating
the scalar modulus of continuity. Thus (LP3) gives the
desired upper bound.

If the occupied weight tends to zero, the weighted pinching
cost still tends to zero. For precision, use a fixed parent
projection of mass $w_0$ as in the small rotation proof.
For a fixed $g$, the dyadic shell argument now uses weighted
binary informations. Each is at most $w_0\log 2$ and,
within shell $i$ at depth $j$, at most
$C_{I,g}\sqrt{2^{i-j}}$ by the **unnormalized** second
moment bound and the binary estimate. In fact the normalized
trace bound is $C_I g\,2^{i-j}/\sqrt{w_0}$, and multiplying
the information by $w_0$ only improves the stated bound.
The shell index costs at most $w_0$ times a bounded entropy.
Hence the same summation and diagonal choice give $o(1)$.
For this transfer and the later box comparison one may add
a fixed erasure outcome of the missing mass, since all
operations preserve the flag. In the projected state
(LP3) holds multiplied by $w$. The weighted classical
information tends to zero by the [small-weight argument](FLUCT_DEPHASE.md#entropy-inside-the-boxes)
using the integrated conditional maximum and count second
moment on a fixed parent. The weighted excitation information
is at most the weighted marginal excitation entropy, which
vanishes by the uniform entropy tails and the vanishing
weight on every fixed truncation. The derivative term is
bounded by $b C_R L^2/Z$ without normalizing. Compare the
unnormalized laws as above, without any lower bound on
$w$. This proves (LP1) along all weight subsequences.

Finally the [local physical comparison](FLUCT_FIELD.md#transfer-to-physical-counts)
costs a power of $\lambda$ times powers of $Z$ in trace
norm. The filtered laws have density cap $C Z$. For the
full dephasing gain use the finite label estimate with
one more rotation than sites, whose log count is $O(Z^2)$.
Both comparisons therefore cost $o(1)$.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
