# One-speed circle spectrum on physical four-state rings

**[Proved, simultaneous limit.]** For each $m=3,4,5,6$
use the [four-state nearest-neighbour model](README.md)
on $bJ$ physical sites, $b=2m+4$. There are schedules with
a **single limiting speed** in which the complete low
spectrum including multiplicities and the centered trace
converge to those of the parity-projected free fermions
with Virasoro charges $c_L=c_R=m$, repeated $b$ times.
All ring states enter the comparison.

More precisely, take $4\mid J$, $s\downarrow0$, $Js\to\infty$
and
$$
 \Delta=\lambda^2,\qquad U\ge\lambda^{-3},\qquad
                  J^2\lambda/s\longrightarrow0 .
$$
Choose the controls below, giving absolute speeds
$v s(1+o(1))$ in the active coefficient, $v>0$ independent
of $J$. Write $f(0)$ for the physical thermodynamic ground
energy **per $b$ sites** at those same parameters. Put
$$
               Y_J=\frac{J}{\Delta v s}(H-J f(0)).
$$
For every fixed $z>0$, setting $q=\exp(-2\pi z)$,
$$
\begin{aligned}
 \lim_{J\to\infty} b^{-1}\operatorname{Tr}e^{-z Y_J}
    ={}&\frac{q^{-m/12}}2
         \left[\prod_{\ell\ge0}(1+q^{\ell+1/2})^{4m}
               +\prod_{\ell\ge0}(1-q^{\ell+1/2})^{4m}\right]\\
       &+2^{2m-1}q^{m/6}\prod_{\ell\ge1}(1+q^\ell)^{4m}.            \tag{1}
\end{aligned}
$$
Every fixed ordered level converges to the corresponding
energy of $b$ copies of this series, with exponent $a$
of $q$ giving energy $2\pi a$. In particular the physical
ground energy obeys
$$
 E_0(bJ)=J f(0)-\frac{\pi m}{6J}\Delta v s
                              +o(\Delta s/J).
$$
For example $s=J^{-1/2},\lambda=J^{-3},U=J^9$ satisfy
the scale conditions. The schedule involves shrinking
pockets, changing microscopic controls and a vanishing
velocity. The trace tests the energy spectrum with
no momentum insertion. It does not establish a CFT
for any one fixed microscopic bond.

## A choice of controls

Use the common width choice of [the splitting calculation](README.md#prescribing-the-speed-ratios)
giving $v=2\gamma |q_{m,*}|$ in its notation. Move the
$m$ resulting angles in $(0,\pi/2)$ to the nearest
multiples of $2\pi/J$ and set their squared cosines as
the new roots. The local inverse prescribes the physical
controls uniquely in its neighborhood. One may additionally
perturb each rounded angle by $o(1/J)$, for example to
avoid all extra integer relations. The four copies of
each angle on the full momentum circle have the same
rounding property because $J$ is even.

Splits of size comparable to $s$ in angle stay distinct.
At an interior double root the two new $x$ values retain
their separation up to relative $o(1)$. Near $x=0$,
if present, the one new square root of $x$ retains
its size up to relative $o(1)$. The speed formula
therefore gives the same common asymptotic, since the
other factors converge continuously. In all four models
there are $4m$ simple signed zeros on the full circle.

## Uniform estimates across a closing pocket

Let $h(k)$ be the spin excitation matrix in the
[ordinary convention](../d4_crossings_20261219/MATCHING.md#thermal-comparison)
or [signed convention](../d4_crossings_20261219/TWO_BLOCKS.md#reference-on-the-suffix).
Any overall sign change of the active symbol leaves
the speed and zero set unchanged. Denote its signed
eigenvalues by $h_j(k)$. The spectator modes when present
are uniformly gapped. In disjoint fixed arcs about the
limiting touchings there is only one eigenvalue near
zero, separated from all others. The nonzero adjugate
trace and quadratic order at the limit ensure after
shrinking the arcs that this eigenvalue has second
derivative of constant sign bounded away from zero,
and derivatives through third order bounded above in
magnitude uniformly. Inside each arc, with zeros
$k_-<k_+$ separated by $\asymp s$, its absolute value
is comparable to
$$
                    |k-k_-|\,|k-k_+| .
$$
This follows from the interpolation remainder on the
three nodes, including for $k$ outside the two roots.
The comparison controls the inverse slope all the way
to the center of a pocket. Away from these arcs the
absolute spectrum has a positive uniform lower bound.

The number of positive mesh energies up to $x$ in
either twist is at most $C(1+Jx/s)$, including any
zero modes. Indeed the larger of the two distances
is at least $c s$. For any fixed number of mesh steps
from a root, Taylor expansion scaled by $J/(v s)$
has error $O(1/(Js))$ from curvature, plus $o(1)$
from the speed and any offset. Thus positive energies
near each signed crossing give one sequence
$2\pi(\ell+1/2)$ for $\ell\ge0$ on the antiperiodic
mesh and $2\pi\ell$ for $\ell\ge1$ on the periodic
mesh, in addition to the periodic zero modes. One side
of each signed crossing contributes positive energies,
with its particle-hole partner accounting for the other
side. The counting bound makes the tail in the log
of the excitation product uniformly summable at each
fixed $z>0$.

## Vacuum energies and the spin projection

The unrestricted vacuum in a twist has energy
$-\tfrac14\sum_k W(k)$ up to the common scalar, with
$W(k)=\sum_j |h_j(k)|$. The bulk subtraction uses the
same sum with the mesh replaced by $J$ times normalized
integration. For mesh offset $\nu=0,1/2$, the difference
between vacuum and bulk is
$$
 \frac{\pi}{2J}\sum_{\text{zeros }a}|v_a|
       B_2\!\left(\left\{\nu-\frac{J k_a}{2\pi}\right\}\right)
                +O(J^{-2}),\qquad B_2(t)=t^2-t+1/6 .              \tag{2}
$$
Here $v_a$ is the actual signed slope. Indeed $W'$ jumps
by $2|v_a|$ at a simple zero. Away from the zeros
the regular second derivative has uniformly bounded
variation by the arc bounds and smooth spectral calculus
on the gapped parts. Integration by parts at frequency
$j\ne0$ gives
$-\sum_a |v_a| e^{-ij k_a}/(\pi j^2)+O(|j|^{-3})$
for the Fourier coefficient. Summing at nonzero
multiples of $J$ gives (2), using the Fourier series
of the displayed quadratic, obtained by two integrations
by parts. Its error disappears after scaling by $J/(vs)$.
Thus the two centered energies converge to
$-\pi m/6$ for the antiperiodic vacuum and $\pi m/3$
for the periodic one.

The [spin seam](../d7_torus_20261219/OFFSETS.md)
requires even parity in the antiperiodic sector and
odd parity in the periodic sector. In the signed case
use active parity as in (15) of the
[signed spin calculation](../d4_crossings_20261219/TWO_BLOCKS.md#reference-on-the-suffix).
The antiperiodic vacuum is even. Indeed on $0<k<\pi$
the parity change from an onsite vacuum for each
$(k,-k)$ pair is the change of negative rank modulo
two. The active matrices at $k,\pi-k$ are complex
conjugates and the gapped spectator rank is constant.
The reference onsite rank is constant as well.
The ranks thus pair equally since the antiperiodic
mesh for $4\mid J$ misses $\pi/2$. This proves even
parity and gives the first term of (1) by even projection.

For exact rounding there are $4m$ real periodic zero
Majoranas, or $2m$ complex zero modes. Under $o(1/J)$
angle changes the same $2m$ modes have scaled energies
$o(1)$ by particle-hole pairing and Taylor expansion.
Either required parity of these occupations gives
asymptotically $2^{2m-1}$ configurations per fixed
choice of the other modes. This proves the second term
without requiring a periodic vacuum parity convention.
The finite-window level statement for the spin model
follows by ordering these modes, since the remaining
scaled energies tend uniformly to infinity as one
leaves larger fixed mesh neighborhoods.

## Returning to the full physical chain

Apply [the two-label matrix comparison](../d4_crossings_20261219/TWO_BLOCKS.md)
also at zero second amplitude for the ordinary examples.
Its constants can be taken uniform here. The length
and slope margins have a common lower bound, the wall
gap is positive uniformly and the fixed-size path and
spectator gaps stay open in a compact neighborhood of
the limiting parameters. All earlier rotations use
these gaps and bounded local norms. No active speed or
distance between zeros is used to prove (14).

The energy error per cell is $O(\Delta\lambda)$ including
[the bulk centering](../d4_crossings_20261219/TWO_LIMITS.md#general-comparison-and-finite-spectra).
It changes the scaled total by $O(J^2\lambda/s)=o(1)$.
The perfect sectors give $b$ copies. As in the block
trace argument there, repairing defective blocks costs
at most $C\Delta$ per uncovered site against a penalty
at least $c\lambda$ per such site. In scaled units
the residual penalty is at least $c'J/(\lambda s)$ per
site. The binomial correction at trace parameter $z$
vanishes. The reference trace and minimum stay bounded
by the estimates above, so the full trace comparison
gives (1). Min–max on the matrix inequality and the
perfect-sector compression gives the ordered levels.

Codex GPT-6, 2026-12-19. No independent review.
