# The shifted atom at a moving minimum

**[Proved.]** In the physical qubit near the
[tilted resonance](RESONANT_ANGLE.md) take $(k,H)$ near
$(0,h)$ and $\mu=E_1+z$ with $z$ small. The physical
forward hopping is $iu e^{i\theta}/2$ in (23).
There is a real analytic connected atom coefficient
$s(k,H,z)$, even in $k$, with
$$
           s(0,H,z)=\sigma(4+H,z)
$$
from [the symmetric calculation](ATOM.md). In particular
$s(0,h,0)=-44.0622127996\ldots$.
Below we give a local formula for the full shift, with
one gapped three-particle inverse. In the angular
pressure problem even an $O(k^2)$ error in the
coefficient can exceed the chemical resolution.

Use scaled units and the moving gauge with phase
$e^{-i\pi/4}(i e^{-ik})^j$ on a creation. Write
$\mathcal K=\mathcal M_c+\sin(2k)\mathcal I+
(H-h_c)\mathcal D-zN$ and let $m,d,\rho$ be the
means of $\mathcal M_c,\mathcal D,N$ per site. Use
the [tilted vacuum subtraction](SLIDING.md#physical-source-subtraction).
After local rotations, the bulk Hamiltonian per chain is
$$
 \mathcal K+\epsilon^2 s(k,H,z)N+
 \epsilon^2 A_{F;k}+\epsilon^4 L c_{\rm loc}+V.
                                                                    \tag{26}
$$
Here $A_{F;k}$ is the [quartet source](FOUR_PRESSURE.md)
with the extra multiplier $\exp(-4ikx)$ on creation
starting at $x$. The relative profile $F$ is exponentially
localized, tending to (19) at the base point. The scalar
$c_{\rm loc}$ tends to [the value at $u_c$](VACUUM_LOCAL.md).
Up to bounded ends, the error in mean per site obeys
$$
 \frac{|\langle V\rangle|}{L}\le C\left(
 |\epsilon|\sqrt{md}+
 \epsilon^2(d+\sqrt{\rho m})+
 |\epsilon|^3\sqrt d+\epsilon^4\sqrt\rho+|\epsilon|^5\right).
                                                                    \tag{27}
$$
The comparison is on the blockade after the
[physical penalty reduction](FOUR_SPIN.md). The constants
are uniform on a sufficiently small neighbourhood.

## A formula without a disconnected subtraction at infinity

Perform the [penalty rotations](REDUCTION.md) through
degree six. As in (24) call the first two perturbations
of $\mathcal K$ in scaled units $B,C$. For the first
source rotation take $S_2$, the pure pair creation
minus adjoint with the coefficients $J^{-1}v$ of
[the tilted pair problem](SLIDING.md#physical-source-subtraction),
transformed from physical coordinates. Form
$$
       B'=B+[S_2,\mathcal K],\qquad
       C'=C+[S_2,B]+\tfrac12[S_2,[S_2,\mathcal K]].
$$
Let $s_2$ be the neutral one-particle row sum of $C'$
after removing its vacuum scalar. Both are local
operations. In each interval first subtract its empty
diagonal times the identity, then sum the one-body
matrix over output and input for one representative
per translate. This is absolutely summable even with
the two extra length factors. In this rule include
every legality test in the interval.

The vacuum column of $B'$ vanishes. Apply its raising
part to an input of constant one-particle amplitude
one, and at output $(x,x+i,x+i+j)$ extract
$\exp(i(\pi-2k)x)$. Call the resulting profile $Y$.
It decays exponentially in $i+j$. Indeed, subtract
the pure pair terms as in [the local column argument](ATOM_FORM.md#the-order-one-cancellation).
They sum to zero, and every remaining term has to
contain the input and all three outputs. The phase
follows from the two extra particles and translation
invariance in physical coordinates.

Write $A$ for the three-particle fibre of $\mathcal K+z$
on this same phase, acting by compressed hops on ordered
coordinates. At $(k,H,z)=(0,h,0)$ it has gap at least
$3u_c-13>0$ by [the three-body bound](ATOM.md#three-particle-inverse).
It stays positive by operator-norm continuity, since
there are boundedly many entries in each row and column,
with changes uniform in both spacings. The same exponential
weight argument used there gives an exponentially localized
$q=A^{-1}Y$. Include the raising monomials
$$
  e^{i(\pi-2k)x}q_{ij}\,P n_x b_{x+i}^\dagger b_{x+i+j}^\dagger P
$$
minus adjoints in a second generator $S_3$ at strength
$\epsilon$. The first-order constant column is now
zero. The desired formula is
$$
                s=s_2-\langle Y,A^{-1}Y\rangle .                \tag{28}
$$
Indeed $S_3$ annihilates the vacuum. On the constant
one-particle column the new second-order diagonal is
changed by $-2\operatorname{Re}\langle Y,q\rangle+
\langle q,Aq\rangle$. All contractions here are already
localized, so formulas per translate are obtained on
long intervals with bounded end errors. At zero tilt
these are the sequential rotations of [the quartet proof](QUARTET.md#fixing-the-basis).

All these constructions are real analytic. Conjugating
a fibre by a small exponential weight changes its
operator norm by a uniformly small amount in the
sense that the difference from the original matrix
is small. The inverse series then works locally in
the parameters as well. Removing the common phase
of each charged monomial leaves only phases on
bounded or exponentially summable displacements,
so a small complex neighbourhood suffices throughout.
In the moving gauge complex conjugation takes $k$ to
$-k$ at fixed $H,z$, including the microscopic pair
amplitude $(-1)^j e^{-ik(2j+1)}$. The formulas for
the generators respect this conjugation. Thus (28)
is even. Extracting the entire order-two vacuum
quartet and the order-four empty scalar gives the
stated continuity properties of (26).

## A bound for imaginary one-particle hopping

The estimates (4) and the column cancellation of
[the symmetric form proof](ATOM_FORM.md) apply with
$\mathcal M_c$, by the [uniform profile estimates](RESONANT_ANGLE.md).
An extra step is needed for the neutral one-body
kernel. It is Hermitian and translation invariant,
and may now be complex. Write $w_y=b_y\psi$ for
annihilation on a normalized pure state, using
purification if needed. For any positive integer $l$,
$$
 \left|\sum_y\operatorname{Im}\langle w_y,w_{y+l}\rangle
     -l\sum_y\operatorname{Im}\langle w_y,w_{y+1}\rangle\right|
                  \le l^2 Ld .
$$
Expand the long difference as $l$ unit differences,
replace the left vector by the one at the start of
each step and use Cauchy-Schwarz with
$\sum_y\|w_{y+1}-w_y\|^2=Ld$. Take zero extension.
For a unit step use the insertion lines. With their
positive profiles $W$ and $g=f/W$ the imaginary part
of a hop is
$W_p W_{p+1}\operatorname{Im}(\bar g_p(g_{p+1}-g_p))$.
Summing its absolute value costs at most $CL\sqrt{\rho m}$
by (18) and Cauchy-Schwarz, since the summed line
masses count each particle once. The real part after
row subtraction costs $Cl^2Ld$ by the raw gradients.
This proves the required estimate after summation
against the localized kernel. The use of $m$ in
the unit current bound matters near resonance.

Every other term is estimated as in [(21)](FOUR_SPIN.md).
The one-body coefficient is taken at the actual $z$,
so no chemical replacement error is needed in (27).
At order three every local term still has at least
one end with two or more particles by the count
congruence. All higher remainders have the fixed-order
local Taylor bound. This proves (26)–(28).

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
