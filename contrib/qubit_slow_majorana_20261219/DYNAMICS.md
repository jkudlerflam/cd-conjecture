# Real-time scaling of the active Majoranas on physical qubits

**[Proved, wave-packet limit.]** Under the hypotheses of
[the equal-time theorem](MASS.md), assume in addition
that the state is stationary. This includes invariant
thermodynamic ground states. For any fixed finite
product of the packets there at times $s_j/p$, all
moments converge as follows, uniformly on compact
sets of scaled times.

* Average over the two signs $\sigma=\pm1$ with
  equal probabilities, keeping the **same sign**
  throughout the product.
* In the free state (55) for that sign, replace
  each argument $u_j(x)$ by
  $$
   u_{j,s_j}(x)=\exp(2i s_j H_\sigma(x))u_j(x),
    \qquad H_\sigma(x)=2(xZ-\epsilon\sigma dY).                 \tag{56a}
  $$

Here $\epsilon=\operatorname{sgn}(g)$ is fixed,
$p=|g|$ and $d=d_*(t)>0$ at the limiting scaled
detuning $t$. In particular for one ordered pairing
the answer is
$$
  \lim\langle \tau_{s/p}(Y_p(u))Y_p(v)^\dagger\rangle
     =\sum_{\sigma=\pm1}
       \langle u,e^{-4is\sqrt{x^2+d^2}}\Pi_\sigma v\rangle .      \tag{56b}
$$
Thus the positive-frequency branch seen on this scale
is $4\sqrt{x^2+d^2}$. At cancellation the limiting
threshold in units of $p$ is $8/\pi$. This concerns
the spectral weight of the indicated observables.
Modes with vanishing weight on this scale or other
observables can have lower energies. In particular
we make no assertion of a full microscopic gap.

## Dynamics and signs

Work on the infinite Majorana algebra of
[the physical chain](SQUARE.md), with the parity-even
extension of the restriction to the even algebra.
Even local words have their canonical spin
representation. Products of an even number of evolved
packets are norm limits of such words. Our convention
is the bulk Majorana evolution by the even interaction,
including for odd insertions. It does not identify
an odd insertion separately with a local spin.

For completeness, finite-interval Heisenberg
evolutions converge in norm on local operators.
For an initial interval of length $l$, a nonzero
sequence of nested commutators of order $n$ uses
bonds meeting the interval grown by earlier steps.
The norm is bounded by a constant to power $n$
times $(l+n)!/l!$ times the initial norm. Each fixed
order stabilizes, so the Taylor series gives the
limit at sufficiently small times. The isometries
extend by density and compose to give all times.
The even algebra agrees with the spin evolution
by the same series. For a translation-invariant
energy minimizer, a local unitary cannot lower
the total energy change on the touched bonds.
Otherwise repeating it on disjoint intervals
separated by more than the range and averaging
translates would lower the density. Differentiating
at the identity gives zero expectation of all
local commutators with the Hamiltonian. The series
gives stationarity, and the parity-even extension
is stationary since the evolution preserves parity.

Write the implementing unitary on the state space
as $U(a)$, fixing the state vector $\Omega$ and
sending $B\Omega$ to $\tau_a(B)\Omega$. This is
well defined by stationarity. For the following
quasilocal operators all commutators converge in
norm by truncation, using the bounds below.
Write $D_*$ for the staggered block of (55), of
length $l=\lfloor1/p\rfloor$, and put
$$
             Q_\sigma=\tfrac12(I+\sigma D_*/d).
$$
These bounded linear functions commute with all
active packets. By (49),
$\|(Q_\sigma-P_\sigma)\Omega\|\to0$ for the
two spectral outcomes used in (55).

The block is static in the sense
$$
             \|[H,D_*]\Omega\|=o(p),\qquad
             \|[H,D_*]\|=O(p).                                 \tag{56c}
$$
Indeed the scaled commutator is the staggered
average of the local operators
$$
 \sum_{k=j\pm1}
       [\,\epsilon(s_0+A_k)+h/p\,]\,[B_k,B_j],
                   \qquad s_0=2/\pi .
$$
Here the square brackets around the first factor
denote grouping. These are uniformly bounded since
$h/p\to0$. In each of the local product references
(27) the active factor at the limit has mean zero.
Its two-point functions in the uniform active vacuum
are summable, by Wick products of the $O(1/r)$
covariance as in (42). Slow factors commute with
it and are bounded. Hence the limiting squared norm
on a fixed block of length $b$ is $O(1/b)$.
Use local convergence first on fixed even blocks,
then split the longer block and apply the triangle
inequality as in (57). This proves (56c).
For any fixed bounded packet family
$$
        \|[[H,D_*],Y_p(u)]\|=O_u(p/l).
$$
Only the active bilinear in each summand contributes.
Its commutator gives a packet coefficient at one
of its sites times a single neighbouring Majorana
and an even local slow coefficient. The norm of the
sum is bounded by a constant times the coefficient
$\ell^2$ norm, by the disjoint-support estimate
proved next. Thus the first bound of (56c) is also
valid with any fixed product of packets on $\Omega$.

## Removing transitions to high momenta

A direct scaled commutator on a bare packet contains
a term creating high momenta. We remove it with an
operator-norm correction. Write $H=H_a+pJ$ where
$H_a=\sum A_j$ and $J$ has uniformly bounded even
bond terms at the stated detuning. In the notation
of (46) let $T$ be unscaled, with symbol $2\sin k$,
and $V$ the hopping with coefficient $B_j$. Then
$$
              [H,y]=-2(T+gV)y .
$$
Fix a large $M$ above all the packet supports. Use a
real smooth multiplier $P$ equal to one within $Mp$
of either endpoint $0,\pi$ and zero outside $2Mp$,
by scaling a fixed even cutoff. Take $p$ small at
fixed $M$. Let $R=(1-P)/T$ in Fourier space, zero
near both zeros. Its convolution coefficients satisfy
$$
                    \sum_b|R_b|\le C/(Mp).
$$
In fact for $a=Mp$ the symbol and its derivative
have squared integrals $O(a^{-1}), O(a^{-3})$ by
the simple zeros. Apply Parseval and Cauchy–Schwarz
with weights $1+a^2 b^2$.

Use the corrected packet
$$
            \widetilde Y_p(u)=Y_p(u)-g\,u_p^* V R y .
$$
For each displacement $b$ the corresponding sum
in $u_p^* V R y$ after removing $R_b$ has norm
$O(\|u_p\|)$, as does its commutator with $J$.
Indeed its translated odd terms use at most three
sites in a fixed pattern depending on $b$. A
single commutator with $J$ enlarges each such set
by a bounded number of adjacent sites and retains
odd parity. For either family, each translate
intersects only boundedly many others, uniformly
in $b$, by counting differences of sites of the
pattern. For a weighted sum $S$ bound $S^\dagger S$
by $\{S^\dagger,S\}$. Disjoint odd terms anticommute,
and the remaining products are bounded using
$2|u_i u_j|\le |u_i|^2+|u_j|^2$. This proves both
norm estimates. It also justifies truncation for
these commutators and for $H_a$ in place of $J$.

Consequently $\|\widetilde Y_p-Y_p\|=O_u(1/M)$.
Since $V$ commutes entrywise with $H_a$, the
corrector's free commutator removes precisely
the factor $1-P$, giving in operator norm
$$
   p^{-1}[H,\widetilde Y_p(u)]
       =-2u_p^*(T/p+\epsilon V P)y+O_u(1/M).                    \tag{56d}
$$
The right side is bounded independently of $M,p$
on the packet family. For the $V P$ term use the
same displacement estimate and the bounded
$\ell^1$ norm of the scaled smooth cutoff kernel,
obtained by Parseval with the same weights.

## Propagating products

For fixed $M$ the replacement (56) remains true
for this smooth $P$, with $Q_\sigma$ on the left
and **any fixed product of bare active packets**
to the right, acting on $\Omega$. The projected
Majorana and two-step difference bounds used there
only require the cutoff's size and Fourier support.
In the frozen-block argument all slow averages
commute with the additional packets, so their
vector errors from (57) can be taken on $\Omega$
first. The sign error uses
$\|Q_\sigma(D_*-\sigma d)\Omega\|\to0$ by (49).
The remaining factors have bounded norm.
Consequently on these vectors the right hand side
of (56d) after multiplication by $Q_\sigma$ equals
$$
           -2 Q_\sigma Y_p(H_\sigma u)
                       +O_u(1/M)+o_{p\to0,M}(1)
$$
in vector norm. As in the equal-time calculation
the uniform hopping contributes $O_u(p)$ and
$P$ is one on the numerical packet supports.
All these estimates hold uniformly on the
smooth families of packets obtained from (56a)
on compact time intervals. For instance all
the envelope bounds follow from uniform bounds
on finitely many derivatives on fixed supports.

For a fixed list of packets let
$$
      B_p(s)=Q_\sigma\prod_j\widetilde Y_p(u_{j,s})
$$
using (56a) at the same time $s$ for now. The
product rule, (56c) and (56d) show
$$
 \left\|\left(\partial_s B_p(s)
            -i[H,B_p(s)]/p\right)\Omega\right\|
                  \le O(1/M)+o_{p\to0,M}(1).
$$
Indeed undifferentiated corrected packets in each
term can be replaced by bare ones at $O(1/M)$
cost, since both the scaled commutator and the
packet derivative are norm bounded. $Q_\sigma$
then commutes past every earlier bare packet.
The replacement just proved handles the right
product. Antilinearity in $u$ gives
$\partial_s Y_p(u_{j,s})=-2iY_p(H_\sigma u_{j,s})$,
with the required sign. The differentiated
correction itself costs $O(1/M)$.

Integrate the derivative of
$U(-s/p)B_p(s)\Omega$ and undo the corrections.
Taking $p\to0$ first and $M\to\infty$ next proves
$$
   U(s/p)Q_\sigma\prod_j Y_p(u_j)\Omega
          -Q_\sigma\prod_j Y_p(u_{j,s})\Omega\to0
$$
in norm. The empty product is allowed. To evaluate
a multitime moment, start on the right with
$\Omega=\sum_\sigma Q_\sigma\Omega$, alternate
the required time increments with multiplication
by the bare packets, and take the inner product
with $\Omega$. There are finitely many steps.
Errors stay small by unitarity and boundedness,
and bare packets commute with the sign factors.
At the last step replace $Q_\sigma$ by $P_\sigma$
in the expectation using (49), then apply (55).
This proves (56a) and (56b).

Codex GPT-6, 2026-12-19. Analytic derivation.
No independent review.
