# The density law holds for a physical nearest-neighbour qubit bond

**[Proved.]** Use [the microscopic Hamiltonian (23)](REDUCTION.md)
and the [subtracted pressure](SOURCE.md) with
$\mu=2-2u+z$, $u$ close to $u_c$. Let $\rho_{\rm spin}$ be
any thermodynamic limit point of the **physical** density
$L^{-1}\sum_j\langle n_j\rangle$ in unrestricted ground states.
Take the bulk limit first. Use the following two choices
of scales from [the gas equation of state](DENSITY.md).

| Regime | Energy scale $Z$ | Density scale $s$ |
|---|---|---|
| $\kappa=u-u_c\ge0$, $z>0$ | $z$ | solution of $A_\kappa(s)=z$ in (21) |
| $\delta=u_c-u>0$, $z\ge-a\delta^2\Lambda$ | $\delta^2\Lambda+\max(z,0)$ | $\sqrt{Z\log(1/Z)}$, $\Lambda=\log(1/\delta)$ |

Here $a>0$ is sufficiently small. For small $Z>0$ and
$0<|\epsilon|\le c_0\sqrt Z$ with a sufficiently small
fixed $c_0$,
$$
 \begin{aligned}
 |P_{\rm spin}(z,u)-P(z,u)| &\le C\frac{|\epsilon|}{\sqrt Z}\,Zs,\\
 P_{\rm spin}(z,u)&\asymp Zs,\qquad \rho_{\rm spin}\asymp s .
 \end{aligned}                                                     \tag{29}
$$
In particular the pressure has vanishing **relative** error
when $\epsilon^2=o(Z)$. No number or parity sector is imposed
in the qubit result.

At $u=u_c$ one obtains the physical density
$\asymp\sqrt{z\log(1/z)}$ for $\epsilon^2\ll z\ll1$.
At $u=u_c-\delta$ and $z=0$ it is
$\asymp\delta\log(1/\delta)$ if
$\epsilon^2\ll\delta^2\log(1/\delta)\ll1$.
These moving windows do not reach arbitrarily small $Z$
at fixed microscopic couplings. The subtracted pressure
is a difference of ground energies with a specified analytic
background. There is no assertion of an exact empty phase
for nonzero pairing.

## Uniform bounds on states used in the comparison

Use [the rotated Hamiltonian](SOURCE.md). On either the gas or
the rotated side let $\rho=\langle N\rangle/L$ and
$M_*=\langle\mathcal M\rangle/L$. The lower estimates in
[the gas proof](DENSITY.md) give, in the thermodynamic limit,
$$
 \langle K\rangle/L\ge c M_*+c\rho\,A(\rho)-C Z\rho ,
 \qquad
 A(\rho)=\begin{cases}
     A_\kappa(\rho)&u\ge u_c,\\
     \rho^2/\log(e/\rho)&u<u_c .
 \end{cases}                                                     \tag{30}
$$
Indeed on the bound side the dyadic estimate retained half
the critical form, and on the other side one can reserve a
fixed part of that form in the density bound. This holds for
superpositions. The forms conserve number, and sectors with
density at least $\rho/2$ account for at least half the particle
mass. The function $A$ is increasing and $A(\rho/2)\ge cA(\rho)$.
The finitely many lowest particle counts omitted by the
finite-volume density bound give vanishing errors per site.

By [(27)](SOURCE.md), (30) remains true for $K+V_\epsilon$
with changed constants and an extra $-C\epsilon^4$ on the
right. Both minima are at most $O(\epsilon^4)$ per site by
testing the empty state in the rotated coordinates. On either
minimizing sequence we obtain
$$
                  \rho\le C s,\qquad M_*\le C Zs .
$$
To see this, $A(s)\asymp Z$, $A(ts)\ge t A(s)$ for $t\ge1$
in range, $s\gtrsim\sqrt Z$ and $\epsilon^4\le C Z^2\ll Zs$.
Insert these estimates into [(26)](SOURCE.md) on both sequences.
In addition to $C|\epsilon|\sqrt Z\,s$ the errors per site
are bounded by
$$
       C(\epsilon^2 s+\epsilon^2\sqrt{Zs}
                   +|\epsilon|^3\sqrt s+\epsilon^4),
$$
all at most $C'|\epsilon|\sqrt Z\,s$.
Testing the two minima against one another proves the first
claim in (29). The pressure estimate follows from
$P\asymp Zs$ on choosing $c_0$ small enough.

## Returning to physical observables

Only $Q=P_{\rm spin}-\epsilon^2\gamma$ has the direct
variational slope in $z$. For $d>0$ every physical ground
density obeys
$$
       [Q(z)-Q(z-d)]/d\le \rho_{\rm spin}
                        \le[Q(z+d)-Q(z)]/d .
$$
This follows by testing that state at the shifted chemical
potentials in (23) before taking the limit. The derivative
of $\gamma$ is uniformly bounded. At $d=Z$ the larger
pressure is at most $C Zs$, giving the upper density bound
since $\epsilon^2=O(Z)=o(s)$. For the lower bound take
$d=D_0 Z$ with $D_0$ a sufficiently large fixed constant.
At $z-d$ the gas form is bounded below by
$c\mathcal M+c ZN$ using [(16) with the retained critical form](EXCLUSION.md).
Equation (27) then gives $P_{\rm spin}(z-d,u)\le C\epsilon^4$.
The pressure difference is at least $c'Zs$ after accounting
for the smooth background, proving the claim. This last step
avoids identifying the number operator before and after the
two rotations.

The statements concern zero-temperature thermodynamics.
They give no Virasoro central charge at fixed coupling.
Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
