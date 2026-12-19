# All pressure limits at the logarithmic angular threshold

**[Proved.]** In [the moving qubit comparison](PAST_FOUR.md)
fix real $\beta,w$, $t\ge0$, and let the angle tend to zero
subject only to
$$
              \sin^2(2k)\log(1/\lambda)\longrightarrow q_* .
$$
Use any fixed pairing schedule in (42) as a function
of $\lambda$. Take the thermodynamic limit first.
For both the gas and the unrestricted physical qubit set
$$
 Y_\lambda=\frac{B}{\lambda^3}
 \begin{cases}
       \Pi_0 &\text{in the conserving gas},\\
       P_{\rm spin}-\epsilon^4 D(k) &\text{on physical spins}.
 \end{cases}
$$
Then the **exact set of possible limits**, varying
the approach to the threshold, is the extended interval
$$
    [A,+\infty],\qquad A=\sup_{p\ge0}(wp-2b\beta p^2).            \tag{43}
$$
In particular the following alternatives are exhaustive.

| controls | conclusion |
|---|---|
| $\beta<0$, or $\beta=0,\ w>0$ | $Y_\lambda\to+\infty$ on every approach |
| $\beta>0$ | every limit from $w_+^2/(8b\beta)$ to $+\infty$ occurs |
| $\beta=0,\ w\le0$ | every limit from zero to $+\infty$ occurs |

With the pressure subtraction in (29) alone and
$\epsilon^2/e\to r<\infty$, add $r^2D(0)$ to this
set in the spin case. Formula (43) is a classification
given only the leading logarithmic scaling, leaving the
finer law on particular trajectories, such as exact
equality at every scale, undetermined when $A<\infty$.

## Lower bound

Use the [drifting packets](EXPONENTIAL.md#matching-packets-carrying-a-small-common-momentum)
at density $\nu=p\lambda$ for arbitrary fixed $p>0$.
Their padded density is asymptotic to $\nu$.
In the estimates preceding (BI) one can take
$\sin^2(2k)\log(1/\nu)\to q$ at **any** finite $q$
near $q_*$. Indeed the real cost bound uses only
$c\to1$ and the drifting cost is obtained by Taylor
expansion at momentum $-2B_1\sin(2k)\nu/h$. Its sign
is used only in the last inequality of (BI). With
the added gradient coefficient $\beta\lambda/B$,
chemical excess $w\lambda^2/B$ and nonnegative
entropy contribution, this gives
$$
 \liminf Y_\lambda\ge
       wp-2b\beta p^2-C_3(1-q/q_*)p^3 .
$$
The vacuum allows $p=0$. The gas argument transfers
by (42) throughout a neighbourhood of $q_*$. At the
threshold take the supremum. At every fixed $q$
slightly above $q_*$ it gives divergence regardless
of the controls.

## Attaining the whole set

Suppose $A<\infty$. For fixed $q_-<q_*$ use
$\sin^2(2k)=q_-/B$. By (29),(42) the limit is the
supremum in the last display with $q=q_-$.
It increases to $A$ as $q_-\uparrow q_*$, by taking
the two suprema in either order.

Choose $q_{-,n}\uparrow q_*$ and
$q_{+,n}\downarrow q_*$ strictly on either side
inside (42). For every sufficiently small $\lambda$
depending on $n$, the first scaled gas pressure is
within $1/n$ of its subcritical limit and the second
exceeds $n$. Use a decreasing sequence of cutoffs to
advance $n$ to infinity as slowly as necessary.
The two endpoints now attain $A$ and $+\infty$.
For any intervening finite value use the intermediate
value theorem at each sufficiently small $\lambda$.
Indeed choose the positive small branch of $k$.
The bulk gas pressure at fixed scale is continuous
in the hopping and prices, by the per-site norm
bound on their differences and the variational
principle, also at zero temperature. The chosen
angles are squeezed between the two endpoint
schedules. The same choices work on the physical
qubits by the uniform $o(1)$ error of (42).

For example at $\beta=w=0$ one may attain both
zero and arbitrarily large normalized pressure
with identical limiting $q$, temperature and
pairing schedule. A single continuous extension
of the subcritical answer therefore cannot describe
this regime.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
