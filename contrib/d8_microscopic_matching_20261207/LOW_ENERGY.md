# What the local expansion controls in a physical ground state

December 7, 2026. **[Proved.]** Fix the bond, wall sector and controls
of the [normal form](NORMAL_FORM.md), including $n$, and write $J$ for the
number of cells. Let $K_J$ be the dimensionless order-$t^{12}$ spin
Hamiltonian on the pinned payload, including its correct closing bond.
Let $e_J=\inf\sigma(K_J)$. Let $E_J(t)$ be the microscopic sector bottom
over all additive charges. The scalar per cell is
$s(t)=\lambda^2(\nu-2F_{\rm ret})+t^{12}c_2$, with $F_{\rm ret}$ the
zero-conversion return denoted by $F$ in the normal form. For all $J\ge3$,
at sufficiently small $t$ depending only on the fixed controls,

$$
\left|E_J(t)-Js(t)-t^{12}e_J\right|\le C_n Jt^{14}.
\tag{1}
$$

If the symbol $h(k)$ of $K_J$ has $2F$ simple, transverse Fermi
points, a symmetry-invariant microscopic ground state converges on
each *fixed* interval to the embedded, negative-energy Slater sea as
$J\to\infty,\ t\downarrow0$ jointly. Here the symmetries are full-cell
translation and the physical charge $U(1)$. Any common eigenvector
of translation, charge and the ground energy gives such a state.
One can also take the symmetry average of any ground density matrix.
In particular, for the actual reduced state $\rho_{J,t,\ell}$ on
$\ell$ consecutive physical cells,

$$
\lim_{\ell\to\infty}\frac{1}{\log\ell}
  \lim_{\substack{J\to\infty\\t\downarrow0}}
       S(\rho_{J,t,\ell})=\frac F3 .
\tag{2}
$$

The order of limits is part of (2). The microscopic infrared problem
takes the long-interval limit at fixed nonzero $t$.

## Lifting the band energy through a local channel

Use the rotated frame of the normal form. Let
$q_i=1-P_i$, $p_i=P_i-Z_i$, and $D=\sum_i(h_i+\lambda d_i)$.
For each cell choose the all-zero pinned code vector $\Omega_i$.
Decode a cell density matrix into the code by the trace-preserving
completely positive map

$$
\mathcal D_i(\rho)=Z_i\rho Z_i+
    |\Omega_i\rangle\langle\Omega_i|\,\operatorname{Tr}[(1-Z_i)\rho].
$$

Use the tensor product $\mathcal D$ of these maps. Its unital adjoint
is order preserving, so $\mathcal D^*(K_J)\ge e_J I$ on the full
Hilbert space. For a finite-range term $k_X$ on the code,
$\mathcal D_X^*(k_X)$ is block diagonal on $Z_X$ and agrees there
with the zero extension $\widehat k_X=Z_X k_X Z_X$. Their difference
annihilates $Z_X$ on both sides and has norm at most $2\|k_X\|$.
This construction uses the spin-word closing bond and therefore
also applies before choosing a Jordan–Wigner parity sector.

For a self-adjoint $a_X$ annihilating $P_X$ on both sides,
$a_X\ge-\|a_X\|\sum_{i\in X}q_i$. An annihilator of $Z_X$ satisfies
the same inequality with $p_i+q_i$. Apply these inequalities to the
$\lambda A_X$ and $\lambda^2 B_X$ in the normal form and to the
order-$t^{12}$ lift differences. All their unscaled cell norms are
bounded uniformly in $J$. The negative parts are bounded by

$$
C_n\lambda\sum_i q_i+
C_n(\lambda^2+t^{12})\sum_i(p_i+q_i)\ \le\ D/2
$$

at sufficiently small $t$, since $D\ge\sum_i(\tfrac12 q_i+\lambda p_i)$.
The two remaining interaction errors have total operator norm at most
$C_n Jt^{14}$. The *full* rotated operator $H'$ consequently satisfies

$$
H'\ge Js(t)I+t^{12}\mathcal D^*(K_J)+D/2-C_n Jt^{14}I .
\tag{3}
$$

Conversely, a code ground state of $K_J$ is a trial state for $H'$.
The penalty and the annihilators have zero expectation there. This
proves (1). It also yields the following bound for **any** state of
rotated energy at most $E_J(t)+J\epsilon$, $\epsilon\ge0$:

$$
\frac{\langle D\rangle}{2J}
 +t^{12}\frac{\langle K_J\rangle_{\mathcal D(\rho)}-e_J}{J}
 \le 2C_n t^{14}+\epsilon .
\tag{4}
$$

Both terms on the left are nonnegative. In a rotated ground state,
the average $q_i$ probability is $O_n(t^{14})$ and the average $p_i$
probability is $O_n(t^9)$. The specifically $Q$-wall probability
averages $O_n(t^{14}/U)$ since the cell carrier operator is
nonnegative even with a $Q$ wall. These estimates refer to the rotated
observables. Equation (4) resolves excess energy *per cell*. At fixed
$t$ the extensive uncertainty can exceed a finite-ring level spacing.

One may retain the two-cell interaction $E_X$ of the normal form in
the comparison Hamiltonian. Set
$K_J^{\rm int}=t^{12}K_J+\sum_X E_X|_{Z_X}$ in physical energy units.
Its local terms have norm $O_n(t^{12})$ and the same zero extensions.
Applying the lift and trial arguments of (3)–(4) to $K_J^{\rm int}$
leaves only the $O_n(t^{15})$ error that can mix defects. Thus
$|E_J(t)-Js(t)-\inf\sigma K_J^{\rm int}|\le C_nJt^{15}$, and
the rotated ground-state bound improves to $\langle D\rangle/J
\le C_n t^{15}$. This refinement does not require solving the
interacting logical Hamiltonian.

## Filling and fixed-window convergence

Use an ordinary periodic Jordan–Wigner convention for the $nJ$
logical fermions. Replacing the parity-dependent closing bond by
ordinary periodic hopping changes the operator and its bottom by
$O_n(1)$ in total norm. In the momentum eigenbasis of this free
Hamiltonian let $e_a(k)$ be its eigenvalues and $m_a(k)\in[0,1]$
the occupations in the decoded state. Define a particle/hole error
$b_a(k)=m_a(k)$ above zero and $b_a(k)=1-m_a(k)$ below zero. At
zero set $b_a(k)=m_a(k)$, filling strictly negative energies.
For a ground state, (4) implies

$$
\frac1J\sum_{a,k}|e_a(k)|b_a(k)\le C_n(t^2+J^{-1}).
\tag{5}
$$

For all sufficiently small $\delta>0$ there are at most
$C_n(J\delta+1)$ levels in $[-\delta,\delta]$. Compactness gives a
gap away from the crossing neighborhoods and the inverse branches at
each crossing have bounded derivative. Splitting (5) at $\delta$
and taking $\delta=(t^2+J^{-1})^{1/2}$ bounds the average number of
particles plus holes relative to the free sea by $O_n(t+J^{-1/2})$
per cell. This estimate allows arbitrarily small *fixed* Fermi
velocities, with corresponding dependence in its constants.

The microscopic conserved charge $\mathcal Q$ becomes $2N$ on the
code. On a full cell the difference of $\mathcal Q_i/2$ and
$\mathcal D_i^*(N_i)$ is bounded, block diagonal, and zero on $Z_i$.
Charge-neutral rotations preserve the total charge. Equations (4)–(5)
therefore give, for every ground state over all charges,

$$
\left|\frac{\langle\mathcal Q\rangle}{2J}-
\rho_0\right|\le C_n(t+J^{-1/2}),\qquad
\rho_0=\frac1{2\pi}\int_0^{2\pi}\operatorname{tr}1_{h(k)<0}\,dk .
\tag{6}
$$

The step-function rank has only $2F$ jumps, so replacing its integral
by the periodic momentum grid costs $O_n(J^{-1})$. Equation (6)
controls one total filling.

For the local statement take a symmetry-invariant ground state.
The rotations and the decoding preserve its symmetries (the reset
vector is a charge eigenvector). Any subsequential limit of the
decoded states on fixed intervals gives a translation- and
gauge-invariant state of the logical CAR algebra. Neutral local
monomials have a Jordan–Wigner representative on their own interval,
and the charged expectations vanish. Its one-body covariance is a
Fourier multiplier $0\le\gamma(k)\le I$. By (4) its energy density
is $\int\operatorname{tr}[h(k)1_{h(k)<0}]\,dk/(2\pi)$, the Riemann-sum
limit of $e_J/J$. At almost every $k$, diagonal occupations in an
eigenbasis of $h(k)$ must thus be zero at positive energy and one at
negative energy. Positivity of $\gamma$ and $1-\gamma$ then forces
$\gamma(k)=1_{h(k)<0}$. The zero set has measure zero.

A projection covariance determines the whole state even without an
initial Gaussian assumption. An annihilator on the empty subspace
and a creator on the filled subspace each have vanishing squared
norm on the cyclic state vector. Resolve every test vector into
these two subspaces and commute those annihilating operators to the
ends using the CAR. Recursion gives precisely the Slater expectations.
Every subsequential limit is consequently the same filled sea.

On an interval of $\ell$ cells of an invariant state, the probability
outside its joint code is at most $C_n\ell t^9$ by (4). Compressing
to that code changes the local density matrix by at most twice the
square root of this probability in trace norm (Cauchy–Schwarz or
gentle measurement). The extra reset contributions have trace equal
to the discarded probability. Undoing the microscopic rotations costs
$O_{n,\ell}(\sqrt{\lambda/U}+\lambda)$ on any unit-norm local
observable. Indeed the commutator with a finite-range generator is
bounded by twice the interval length times its cell norm. Integrate
each rotation and telescope the finite sequence of conjugations.
Thus the original physical states converge on fixed windows in trace
norm to the code embedding of the free sea. Finite-dimensional entropy
continuity and the free interval theorem give (2), with the integer
Rényi analogues as well. [Entropy of the limiting band](FREE_ENTROPY.md)

## An exact chemical potential and a canonical comparison

For a thermodynamic charge comparison use
$H(t,\mu)=H(t)-t^{12}\mu\mathcal Q/2$, a probe in band units.
The uniform field on the physical letter $1$ is already part of
$H(t)$. That letter's count can change in a conversion. The exact
charge probe commutes with all the rotations, replaces $K_J$ by
$K_J-\mu N$ on the code and adds bounded order-$t^{12}$ defect
terms. The argument for (1) works uniformly on any fixed compact
$\mu$ interval. The physical ray $\chi=\beta u$ at the requested
Hamiltonian corresponds to evaluating at $\mu=0$.

For example, fix a regular $\mu$ and let $\rho$ be the filling of
$h-\mu I$. At physical charges $2N_J$ with integers
$0\le N_J\le nJ$ and $N_J/J\to\rho$, the sector
energy per cell at $\mu=0$ equals
$s(t)+t^{12}e_{\rm free}^{\rm can}(\rho)+O_n(t^{14})$ in the
thermodynamic limit (the same bounds apply to liminf and limsup).
For the lower bound apply (1) to the tilted operator, then add back
$t^{12}\mu N_J$. The limiting free grand energy plus $\mu\rho$ is
$e_{\rm free}^{\rm can}(\rho)$ by filling the one-body levels.
For the upper bound use a free ground state with exactly $N_J$
particles as the code trial state. Its inverse rotation has exactly
charge $2N_J$. Its free energy density tends to the same filled-band
value by Riemann sums and bounded single-particle energies.
All these comparisons use the prescribed wall positions. Canonical
filling constrains a sum of pocket volumes and leaves individual
Fermi-point shifts to the interacting theory.
