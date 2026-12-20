# Physical qubit pressure, entropy and selection at the shifted edge

**[Proved.]** Use the unrestricted nearest-neighbour
[physical qubit parameters and subtraction (29)](ANGULAR_SPIN.md),
thermodynamic limit first, $|k|\le C\lambda$,
$B=\log(1/\lambda)$, $Z=\sqrt B$, $e^2=\lambda^3/B$,
$0<r_\lambda=\epsilon^2/e\le C$. In particular set
$$
 H=h_c+\beta\lambda/B,\qquad
 \mu=E_1+\epsilon^2 s(k,H,0)+w\lambda^2/B,\qquad
 T_{\rm phys}=\epsilon^2 t\lambda^2/(2 B).
$$
Use bounded $\beta,w,t$, $t\ge0$, in the four regimes of
[the gas theorem](FLUCT_PRESSURE.md), with its branches
$p_i$ and $P_i,m_i,A_i$. Let $C_{\rm vac}=\chi_0(F_0)-c_0$
be the exact [quartet constant](QUARTET_BOUND.md), using
the local scalar of (29). Then
$$
 \boxed{\displaystyle
 \frac{P_{\rm spin}}{e^2}
 = r_\lambda^2 C_{\rm vac}
   +\max_i\left[P_i+\frac{F(m_i,A_i,t)}Z\right]+o(1/Z).}        \tag{FS1}
$$
Here $F$ is [the oscillator integral](FLUCT_BAND.md).
Retain the actual $r_\lambda$ and chemical shift. Substituting
their limits need not be accurate enough.

For equilibrium states let $\rho_{\rm spin}$ be mean
occupation and $S_{\rm spin}$ bulk entropy per physical
site. Use the unique weight one if there is only one
branch. At attractive coexistence and in its neighbourhood
take the occupied weight
$a_+=\min(1,\rho_{\rm spin}/(\lambda p_+))$ and
$a_0=1-a_+$. Then
$$
 \rho_{\rm spin}/\lambda=\sum_i a_i p_i+o(1),\qquad
 \frac Z\lambda S_{\rm spin}
       =\sum_i a_i\,\partial_t F(m_i,A_i,t)+o(1).               \tag{FS2}
$$
Only branches within $o(1/Z)$ of the corrected maximum
carry positive limiting weight on convergent subsequences.
The selection and entropy statements also hold for the
symmetric gas in its own temperature units. This is a
bulk entropy density, distinct from the [interval count
entropy](ROOT_COUNT.md).

## Which side wins

Take $\beta\le-c<0$, $v=b^2\beta^2/C_3$,
$p_0^{\rm occ}=-b\beta/C_3$ and $\Delta=w+v$. Define
$$
 L(\beta,t)=
 \frac{F(0,2v,t)-F(v,0,t)}{p_0^{\rm occ}}>0 .                    \tag{FS3}
$$
In the indicated coexistence neighbourhood the occupied
weight tends to one if $\liminf(Z\Delta+L)>0$ and to zero
if $\limsup(Z\Delta+L)<0$. Thus the uncorrected line
$w=-v$ selects the occupied state even at zero temperature.
At $t=0$ the shift coefficient is explicitly
$$
             L(\beta,0)=
       \frac{4v^{3/2}}{3\pi\sqrt h\,p_0^{\rm occ}}.
$$
These are asymptotic statements about a crossover on
sequences of Hamiltonians. They do not assert a singularity
at any fixed positive temperature. At the corrected tie
the limiting weight can require greater precision.

Indeed the local occupied value has
$P_+=p_0^{\rm occ}\Delta+O(\Delta^2)$ near the crossing,
since its derivative in $w$ is $p_+$. The vacuum value is
zero. At $Z|\Delta|=O(1)$ the scaled difference of the
corrected values is therefore
$p_0^{\rm occ}(Z\Delta+L)+o(1)$ by continuity. At
$Z|\Delta|\to\infty$ the classical separation dominates.
Strict positivity is [FB3](FLUCT_BAND.md#comparison-right-at-coexistence).

## Precision of the reduction

Use the [microscopic comparison](THERMAL_PHASE.md#enough-precision-on-the-microscopic-chain)
on both pressure tests, now retaining the common scalar.
In units of $e^2$, its errors from (27), the chemical
replacement and the erased penalty are $O(\lambda^{1/5})$.
Replacing the actual local scalar by $c_0$ costs
$O(\lambda)$ in these units: the degree-four empty entry
in (26) is analytic by the same local products and
[exponentially summable inverses](MOVING_ATOM.md)
used for the atom row. The parameters differ from their
base values by $O(|k|+|H-h|+|\mu-E_1|)=O(\lambda)$.
Taking the empty entry of those analytic local products
preserves the bound. The contribution in pressure has sign
$-r_\lambda^2 c_0$. Replacing the quartet column by $F_0$
and applying [the power estimate (34)](FOUR_RATE.md)
adds $r_\lambda^2\chi_0(F_0)$ with a power-small error.

Finally compare the number-conserving moving gas to the
symmetric gas [in both directions](THIN.md#a-larger-box-at-the-same-parameters)
with the identical $\beta\lambda d/B$ term. On the two
optimizing states the cost in these units is at most
$$
 C(k^2 d+|k|\sqrt{md})/e^2
       =O(\lambda B+\sqrt{\lambda B})=o(1/Z),
$$
where $m=O(e^2)$ is the critical cost and $d=O(\lambda^2)$.
This proves (FS1) by (FC4), including its uniformity.

## Entropy and density by joint secants

For $t>0$ write $E=\sqrt{(h q^2+m)(h q^2+m+2A)}$.
Then
$$
 \partial_t F(m,A,t)=\int_0^\infty\left[
     \frac{E/t}{e^{E/t}-1}-\log(1-e^{-E/t})\right]\frac{dq}{\pi}.
$$
It is continuous also at $t=0$ with value zero. Indeed the
bracket decreases in $E/t$, so use $E\ge h q^2$ to get
integrability and a uniform $O(\sqrt t)$ bound by scaling
$q$ with $\sqrt t$.

Take a subsequence as in (FC4). Vary $w$ to $w+x/Z$ and
$t$ to $t+y$ with the other controls fixed. In the open
regimes allow a slightly larger parameter neighbourhood
if necessary. At $w=0,\beta\ge0$ take only $x=0$, since
$\rho_{\rm spin}/\lambda\to0$ already follows from (29).
Subtract the pressure at $x=y=0$ and multiply the scaled
difference by $Z$. By (FS1) this tends to
$$
 \max_i\{p_i^* x-d_i+F(m_i^*,A_i^*,t^*+y)\}
    -\max_i\{-d_i+F(m_i^*,A_i^*,t^*)\}.
$$
Omit terms with infinite penalty. The true free energy
gives supporting slopes at the origin
$(\rho_{\rm spin}/\lambda,Z S_{\rm spin}/\lambda)$.
The subtraction in (29) changes these inequalities by
$o(1)$ on bounded $x,y$: the smooth vacuum term contributes
$O(\epsilon^2 |x|/\lambda)$, and the other constants are
unchanged. These slopes are bounded by the density estimate
in (29) and a forward entropy secant. At $t^*>0$, every
limiting slope pair thus lies in the convex hull of the
active gradients. Indeed directional derivatives of the
maximum are the maxima of the corresponding directional
derivatives on the active set, so separation excludes all
other pairs. The first coordinate fixes the weights if
there are two branches. For $t^*=0$ use the chemical
secants at $y=0$ and the forward thermal secant together
with nonnegativity. The limiting entropy slope is then
zero. This gives (FS2), also by the same argument directly
with (FC4) for the gas.

## Low scaled temperature after the dilute limit

On the occupied branch with $A$ bounded away from zero,
put $v_s=\sqrt{2Ah}$. Then
$$
     \partial_t F(0,A,t)\sim\frac{\pi t}{3v_s},
                   \qquad t\downarrow0 .
$$
Indeed substitute $q=t x/v_s$ in the entropy integral.
The argument of the bracket tends to $x$ and is at least
$x$. The integral of that bracket in $x$ is
$2\sum_{n\ge1}n^{-2}=\pi^2/3$ by the exponential series.
This identifies the thermal coefficient **after** taking
the dilute limit. It does not determine a fixed-coupling
Virasoro charge.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
