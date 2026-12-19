# Universal exponential rates above the angular threshold

**[Proved.]** In [the shifted qubit window](PAST_FOUR.md)
replace the angular bound by
$$
     k\to0,\qquad \liminf\sin^2(2k)B>q_* .
$$
Keep all the other controls, including
$0<\epsilon^2\le\lambda^{3/2-d}$ and bounded
$\beta,w,t$. Allow $\sin^2(2k)B$ to diverge.
Write $\sigma=\sin(2k)$. For
$P=P_{\rm spin}-\epsilon^4 D(k)$ and every physical
equilibrium density $\rho$, as well as for the
conserving gas pressure $\Pi_0$ and its densities,
$$
  \boxed{\displaystyle
       \sigma^2\log(1/P)\to3q_* ,\qquad
       \sigma^2\log(1/\rho)\to q_* .}                           \tag{44}
$$
In particular $P>0$ eventually, and both pressure
and density exceed their respective scales
$\lambda^3/B,\lambda$ by divergent factors.
The subtraction matters when the allowed pairing
is large. Unlike [the bare atomic example](EXPONENTIAL_SPIN.md),
here the one-particle chemical potential includes the
actual moving atom shift. The physical temperature
is $\epsilon^2 t\lambda^2/(2B)$. No conclusion at
fixed microscopic couplings is used.

## Two auxiliary scales

Set $Q=\liminf\sigma^2 B$. With the exponents $a,d$
in (42), choose
$$
  0<q_-<q_*<q_+<Q,\qquad
       (3+a)q_->3q_+,\qquad
       3q_+-2q_-<(3/2-d)Q .
$$
This is possible arbitrarily close to $q_*$.
Let
$$
   \Lambda=e^{-q_-/\sigma^2},\quad B'=\log(1/\Lambda),
   \quad A=\Lambda^2/B',\qquad \nu=e^{-q_+/\sigma^2}.
$$
Both $\lambda/\nu$ and $\nu/\Lambda$ tend to zero
exponentially in $1/\sigma^2$. Evaluate pressures
at the original parameters and with additional
chemical offsets $\pm A$, denoting the three values
by $P(0),P(\pm A)$. Apply (42) at scale $\Lambda$.
Its hypotheses hold since the spacing and chemical
detunings and temperature rescale to bounded controls
there. Its absolute error is
$O(\Lambda^{3+a}/B')=o(\sigma^2\nu^3)$ at all
three points. In particular the gas limit at $q_-$
gives $P(0),P(A)=O(\Lambda^3/B')$.

For $P(-A)$ use (BK). At zero gradient detuning the [block argument](ANGULAR_LAW.md#uniform-energy-control)
retains $\eta\mathcal M_c$ and costs $o(A)N$
for some fixed $\eta>0$ since $q_-<q_*$. For the
extra detuning use
$\mathcal D\le C(\Lambda N+B'\mathcal M_c/\Lambda)$
and $\lambda/B=o(\Lambda/B')$. The full gas
Hamiltonian at this offset thus dominates $A N/2$
in the bulk. The independent-site upper pressure
$\tau\log(1+\exp(-A/(2\tau)))$ is $o(\sigma^2\nu^3)$,
including by convention zero at zero temperature.
This proves $P(-A)\le o(\sigma^2\nu^3)$.

At zero added offset apply [the negative packet (BI)](EXPONENTIAL.md#matching-packets-carrying-a-small-common-momentum)
at density asymptotic to $\nu$. The additional gradient
and chemical terms per site have size
$O((\lambda\nu^2+\lambda^2\nu)/B)=o(\sigma^2\nu^3)$.
The entropy term only helps. Thus
$P(0)\ge c\sigma^2\nu^3$ by the same comparison.

The positive and negative secants give
$$
   c'\sigma^2\nu^3/A-O(\epsilon^2)\le\rho
                         \le C\Lambda+O(\epsilon^2).
$$
Indeed $D(k)$ is fixed across the secants and the
vacuum subtraction of (29) has slope $O(\epsilon^2)$.
The error is absent for the gas and is negligible
on the spin lower bound by the choice of $q_\pm$.
Let $q_\pm$ tend to $q_*$ to prove both rates.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
