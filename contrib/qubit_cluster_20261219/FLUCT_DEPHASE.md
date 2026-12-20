# Removing the number average at the qubit fluctuation length

**[Proved.]** Under [the physical hypotheses of (FE1)](FLUCT_ENTROPY.md)
including $|k|\le C\lambda$, on $l Z/\lambda$ sites with fixed
$l>0$, write $\rho$ for the unaveraged state and $\bar\rho$
for its number average. Put
$$
                K=\frac{|k| Z^{3/2}}{\lambda},
                \qquad Z=\sqrt{\log(1/\lambda)} .
$$
Then, including at **zero temperature**,
$$
 \begin{aligned}
 K\to\infty &\quad\Longrightarrow\quad
             \|\rho-\bar\rho\|_1=o(1),\\
 K/\sqrt{\log Z}\to\infty &\quad\Longrightarrow\quad
             \mathcal S(\rho)=\mathcal S(\bar\rho)+o(1).
 \end{aligned}                                                     \tag{FD1}
$$
In particular (FQ2) and (FE1) describe the actual state
and its entropy under the respective hypotheses.
These conclusions include attractive coexistence. In
strict vacuum, or for $t\ge\lambda^\eta$ with sufficiently
small fixed $\eta>0$, [the separate proof](FLUCT_ENTROPY.md#temperature-and-vacuum)
requires no tilt. At zero temperature and zero tilt
the occupied number phase is still open.

We may take $t\to0$ by passing to subsequences. First work
in the unaveraged rotated gas. All its number-conserving
estimates apply. Throughout use the total count register
and the excitation factor of [(FR1)](FLUCT_REGISTER.md).

## Pinching into count intervals

Take integers $L$ with
$$
              1\ll L\ll\sqrt Z,\qquad \kappa L\to\infty,
                  \qquad \kappa=|k|Z/\lambda .
$$
They exist by the first hypothesis. Choose the remote
reference distance in (FR2) slowly enough that
$C_R L^2/Z\to0$ and all $O_R(Z^{-1/2})$ trace errors
times $\log Z$ vanish. Partition the count axis into
intervals of $L$ consecutive integers, allowing a shift
modulo $L$ and extending by zeros at negative counts.
Let $\Pi_s$ pinch to this partition at shift $s$. The
average over the $L$ shifts is multiplication of the
$j,j'$ block by $(1-|j-j'|/L)_+$. Equivalently it is
averaging the number rotations with density
$$
              \frac{1}{L}\left|\sum_{j=0}^{L-1}
                                      e^{ij\theta}\right|^2
$$
relative to uniform angle. We claim its trace cost and
entropy gain on the full state tend to zero.

For the constant-mode marginal the rotation estimate
[(SP2)](ROOT_PHASE.md#a-swap-that-also-handles-overlapping-intervals)
holds with its $R=lZ+o(1)$ and $h=O_l(1/\kappa)$.
Indeed its parent size bound becomes $C_l(Z+\lambda T)$,
and the rest uses the same estimates since $R/Z$ is
bounded. For the full state, on $|\theta|\le M/L$ with
fixed $M$, the swap in that proof costs $o(1)$, with
displacement fraction $T/J=O_l(M/(\kappa L)+\lambda/Z)$.
For overlapping intervals swapping just the end pieces
transports the sites in cyclic order up to a cyclic
shift by $T$. On the modes this extra permutation fixes
the constant exactly and converges strongly to identity
on the excitation space. Indeed the step embeddings give
periodic translations through a vanishing distance,
first on continuous periodic tests and then on $L^2$.
Second quantization has the same property by testing
finite-particle vectors. The excitation marginal before
averaging is trace compact by the Haar occupation bounds
in [the local mode argument](FLUCT_WEYL.md#a-single-number-conserving-test-with-two-descriptions),
which require only occupation probabilities. Thus the
extra trace cost vanishes by purification. The residual
angle from the multiple of four costs $O(\sqrt{Z |k|})$.
The angle density above has mass $O(1/M)$ outside the
chosen range by the geometric sum, giving the full trace
claim.

Here are details for the entropy cost. First use only
the constant-mode marginal. Partition the angle into
$|\theta|\le 1/L$ and dyadic shells through $\pi$,
with shell $i\ge1$ ending at $2^i/L$. Shell weights
are at most $C2^{-i}$. The information about the shell
index tends to zero. Indeed for finitely many shells
the conditional output states all approach the same
state by (SP2), so the finite label bound of
[the thermal proof](FLUCT_ENTROPY.md#temperature-and-vacuum)
applies. Group the remaining shells into one label,
whose binary entropy and weighted internal Shannon entropy
are uniformly small as the cutoff increases. Equivalently
condition first on the tail flag, then on the shell.

Within shell $i$ including $i=0$, bisect its containing
interval starting at width $O(2^i/L)$. At level $j$ the
two child averages differ in trace norm by at most
$$
 C_l\left(Z^{-1/2}+
        \sqrt{2^{i-j}/(\kappa L)}+2^{i-j}/(\kappa L)\right)
$$
by (SP2), regardless of the child weights. The information
in each binary split is bounded by a constant times the
square root of this distance, capped at $\log 2$, by
the same finite label bound. Use these bounds through
$J_*=\lceil 5\log_2 Z\rceil$ levels. After that the
mean-count bound gives distance $O(\sqrt{Z 2^{-j}})$
since the initial width is bounded. The summed cost
within shell $i$ thus tends to zero for fixed $i$ and
is at most $C_l(1+i)$ uniformly, by using the cap
for $j<i$ and summing geometric tails thereafter.
This estimates the full angle entropy gain by refining
the partition at each fixed lattice spacing, where
the interval has finite count support. Summing against
the shell weights proves the claim on the constant mode.

We will use the following continuity observation twice.
For states close in trace norm the difference
$\mathcal S(\text{joint})-\mathcal S(\text{first factor})$
changes by $o(1)$ if the second (excitation) factor has
the uniform occupation entropy tails of
[the interval entropy proof](FLUCT_ENTROPY.md#entropy-bounds-uniform-in-the-count-register).
Indeed discard the high modes by the entropy triangle
inequality. Pinch the remaining modes at fixed large
occupation, at a cost bounded by the binary entropy of
the discarded weight. The conditional entropy of the
high part in absolute value costs at most its weighted
excitation entropy and the binary flag costs at most
its own entropy. One may thus replace the high part
by a fixed erasure symbol with arbitrarily small error.
For a fixed finite second dimension $d$ the conditional
entropy changes by at most
$2b\log d+(1+b)H_2(b/(1+b))$ at trace distance $b$,
by the same positive-part mixture argument with range
$[-\log d,\log d]$ and strong subadditivity.
These tails hold both in the original constant/excitation
factorization and after (FR1), since rotations, the
isometry and averaging preserve excitation occupation laws.

Apply this observation to the full state and the averaged
pinching in the original factorization. This proves
the claimed entropy cost. By concavity of entropy there
is a shift with $\mathcal S(\Pi_s\rho)-\mathcal S(\rho)=o(1)$.
It also has vanishing trace cost, since this entropy
gain equals the relative entropy to the pinched state.
Measurement of the positive spectral projector of the
difference and the binary Pinsker inequality suffice
for the trace implication. We use this shift below.

## Recovering the diagonal state inside a count interval

One may separate the local occupied and vacuum labels
at a trace and entropy cost $o(1)$ *before* the count
pinching. Indeed a disjoint fixed sample in the same
parent has the same label with probability $1-o(1)$
by (FL3). Projecting a purification onto label agreement
and tracing that sample gives a block-diagonal state
up to vanishing trace cost. The entropy gain for the
original binary pinching is the information of a fair
choice between identity and a sign on one sector, hence
$o(1)$ by the finite label bound. With a unique branch
there is nothing to separate. In vacuum the weighted
number-averaged entropy tends to zero by (FE1) and its
vacuum proof, and the weighted state tends to vacuum.
Both conclusions transfer before averaging by projection
and entropy monotonicity. The pinchings commute and have
the same final number average. In particular the shift
chosen above also costs $o(1)$ after label pinching,
by relative entropy contraction under that pinching.

For the occupied part take first positive limiting weight.
Use the normalized projected approximation of (FR2).
The $O_R(Z^{-1/2})$ trace error is harmless after any
of the pinchings. For a box $B$ of $L$ counts, demodulate
the vectors by $e^{-ij\theta}$ and replace them on $B$
by their average $v_B(\theta)$. By telescoping and
Cauchy-Schwarz the integrated total squared cost is at
most $C_R L^2/Z=o(1)$ by (FR2). Hence the pinched joint
state is within $o(1)$ in trace norm of the integral
over angle and direct sum over boxes of
$$
 |\theta,B\rangle\langle\theta,B|\ \otimes\
                     \sum_{j\in B} M_j(\theta),\qquad
 |\theta,B\rangle=L^{-1/2}\sum_{j\in B}e^{ij\theta}|j\rangle.
$$
Indeed the constant-vector approximation initially has
second factor $L\operatorname{Tr}_{\rm aux}|v_B\rangle
\langle v_B|$. Substituting the indicated factor costs
the same order by taking the partial trace over count.
All comparisons may be made in the enlarged register
space even if a substituted vector extends outside the
physical range.

Use the integrated independence in (FR2) to replace
$M_j(\theta)$ by $\mu(\theta)M_j$. By (FA1) and (FR2)
one can then use uniform angle, making each first
factor $I_B/L$ after integration. This is already
diagonal in the register. By contractivity the original
pinched state is therefore close to its own number
average. Undo the small pinching costs. For vanishing
occupied weight the trace claim follows directly from
the weight. This proves the first line of (FD1).

## Entropy inside the boxes

By the continuity observation applied to the pinched
and fully averaged states in (FR1), it now suffices to
bound the entropy gain on the **scalar register marginal**.
We may do this after label pinching, separately on the
two components. Its vacuum cost is at most the full
vacuum gain by relative entropy contraction under
tracing out the excitation factor. On the occupied part
the projected approximation changes the weighted gain
by $o(1)$: indeed the gain inside boxes is information
of a uniform choice of $L$ rotations at angles $2\pi j/L$,
and the trace error times $\log L$ vanishes. Use the
finite label bound with an extra erasure output for
missing mass when comparing substates.

Here is a dimension-uniform estimate on the occupied
projected approximation. On each box let $D_L$ be the
Neumann difference matrix with quadratic form
$\sum_{j,j+1\in B}|w_{j+1}-w_j|^2$ and use the reference
$$
                 Q_L=\frac{e^{-b L^2 D_L}}
                             {\operatorname{Tr} e^{-b L^2 D_L}}
$$
for any fixed $b>0$. Its partition function is at most
$1+\sum_{r\ge1}e^{-4br^2}=1+\eta_b$ and every diagonal
entry is at most $(1+2\eta_b)/L$. Indeed the normalized
cosines with site centres $(j+1/2)/L$ give eigenvalues
$4\sin^2(\pi r/(2L))$, $0\le r<L$. The constant vector
has squared entries $1/L$ and the others at most $2/L$.

Keep the classical box and angle variables. Compare
the register state at each pair to
$U_\theta Q_L U_\theta^\dagger$, with $U_\theta|j\rangle
=e^{ij\theta}|j\rangle$. Take as comparison distribution
of the pair the actual box marginal times uniform angle.
By the classical-quantum relative entropy chain rule the
cost at unit occupied mass is at most
$$
 \int\mu\log\mu\,du+I(Y:\theta)+\log(1+\eta_b)
       + b L^2\int\sum_j\|\psi_{j+1}-e^{i\theta}\psi_j\|^2du .
                                                                    \tag{FD2}
$$
Indeed the box is a function of count and the quantum
relative entropy is bounded above by the expected
negative log reference after dropping the nonnegative
entropy. Its difference energy uses only edges within
boxes. Forgetting angle can only decrease relative
entropy. Equivalently use joint convexity along with the
classical weights, first on finite partitions then by
approximation at fixed register size. The new reference
is diagonal and bounded on each box by $(1+2\eta_b)/L$ times
the box probability. Relative entropy to any diagonal
state bounds the number dephasing gain, since one can
insert the actual diagonal state in the entropy difference.
Thus (FD2) suffices. By (FR2) and the second hypothesis
in (FD1), its limsup is at most $\log(1+\eta_b)$.
Take $b\to\infty$.

For clarity, if the occupied mass tends to zero use
(FD2) **weighted** by the projected mass $w$ before
normalizing, omitting it when zero. The last term is
still bounded by $C_R b L^2/Z$ directly on unnormalized
vectors. The angular term is
$\int\nu'\log\nu'\,du-w\log w$ for projected angle
density $\nu'$ of mass $w$. Its comparison to (FA1)
costs $o(1)$ by the same projection and density cap,
without any division by mass. For the information term
replace the parent by the fixed smaller one as in
[the entropy argument](FLUCT_REGISTER.md#the-entropy-of-the-count-conditional-on-angle).
The weighted entropy errors still vanish by adding an
erasure flag and using finite count range. For the smaller
parent the integrated conditional maximum before division
is at most $C/\sqrt Z$ and the unnormalized second moment
is at most $CZ$. Thus at mass $w'$ the normalized conditional
entropy is at least $\tfrac12\log Z+\log w'-C$ and the
marginal entropy at most $\tfrac12\log Z+\tfrac12\log(1/w')+C$.
The weighted difference vanishes. This handles all weights.

Finally transfer to the physical state by the power-small
trace comparison in the moving gauge. The entropy gain
under number averaging is information of at most one
more phase label than the number of sites by using the
full discrete rotation average. Its variation therefore
costs $o(1)$ by the finite label estimate since the log
of this label count is $O(Z^2)$. This finishes (FD1).

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
