# An unattenuated pass band and a stronger qubit bound

**[Proved.]** For a fixed nearest-neighbour quadratic
qubit Hamiltonian, the following single prescription
works on every ground sector as soon as
$1\ll L|q|\ll L$. It also has a uniform
dimension-only finite-size bound over the whole
class. Linear transitions eventually enter the
pass band at **full** weight.

Use the [same physical measurement, scale and free
hypotheses](FILTER.md), including arbitrary ground
spaces, and put $x=|q|\in(0,\pi]$. For $\gamma=\mathcal J
x\eta$ use the positive weight
$$
 w(\omega)=\frac{\mathbf1_{\omega\ge\gamma}}{\omega^2}
$$
at positive energy, zero at energy zero. Keep the
zero convention at $\mathcal J=0$. Write $R$ for the
resulting response. Take
$$
 \eta=\max\{\sqrt x,(Lx)^{-1/4}\}
                       \quad (D=2),                              \tag{10}
$$
or for the full free class with $D=2\log_2 d$ take
$$
 \eta=\max\{\sqrt x,(Lx^2)^{-1/3}\}.                              \tag{11}
$$
One has at all finite sizes
$$
 R \le
  \begin{cases}
    [B_2/(16\pi)+64/9]x & \text{in (10)},\\
    [B_D/(16\pi)+2]x & \text{in (11)} .
  \end{cases}
$$
Here $B_2=4+2\pi$ and $B_D$ is as in (7).
The constants are sufficient estimates.
For (10) take $x\to0$, $Lx\to\infty$.
For (11) take $x\to0$, $Lx^2\to\infty$.
Then for a fixed symbol, in the direction of $q$,
$$
                  R/x\ \longrightarrow\ N_{\pm}/(48\pi).
$$
Thus the qubit prescription gets both conclusions
in the entire intermediate-mode window. The general
one enlarges the window of (7). The limit counts
linear branches, with the [same caveats](FILTER.md)
on interpreting this count as Virasoro charge.

## A grid minimum estimate

The estimates on pair creation and on the zero
space in [the finite bound](FILTER.md#ground-sectors-and-a-finite-estimate)
apply unchanged since $w\le\omega^{-2}$. Consider
only a particle forced by the spin parity at a
nonsingular grid minimum $u>0$. Write $J=\mathcal J$.
A superposition splits over momentum, and scattering
to $k+q$ from distinct $k$ has orthogonal outputs.
Take any unit vector $a$ in the minimum eigenspace
at one such $k$. The symbol has
$\|K\|,\|K'\|,\|K''\|\le J$ by the same block
norms as in (6). The second derivative of $K^2$
has norm at most $4J^2$.

At every grid point $K^2\ge u^2 I$ by particle-hole
symmetry on that grid. Hence
$$
 \begin{aligned}
 \sum_b (v_b^2-u^2)|\langle b,a\rangle|^2
    &=\langle a,(K(k+q)^2-u^2 I)a\rangle\\
    &\le\langle a,[K(k+q)^2+K(k-q)^2-2K(k)^2]a\rangle\\
    &\le 4J^2 x^2,
 \end{aligned}                                                   \tag{12}
$$
where $b$ runs through an orthonormal eigenbasis
at $k+q$ with signed energies $v_b$. Every term
on the left is nonnegative. For a scattering
transition let $v=v_b>0$, $\omega=v-u\ge\gamma$.
Then
$$
      \frac{(v+u)^2}{4\omega^2}
                  \le \frac{J}{2\gamma^3}(v^2-u^2).
$$
Equation (12) bounds the scattering response by
$2/(Lx\eta^3)$, at most $2x$ in (11).

## Why one qubit allows (10)

If $u\le Jx$ the weighted amplitude per overlap
has modulus at most $1/2+1/\eta$, so the scattering
cost is at most $(1/2+1/\eta)^2/L$ by orthogonality.
Otherwise $u>Jx$. The symbol then has no zero
anywhere on the circle. A zero would give a grid
absolute eigenvalue at most $J\pi/L\le Jx/2$ by
the derivative bound. The number of positive
bands is constant, and particle-hole symmetry
makes it exactly one in dimension two.

The overlap of $a$ with the negative state at
$k+q$ is at most $Jx/(2u)<1/2$ by taking the
matrix element of $K(k+q)-K(k)$. Hence the unique
positive state's squared overlap with $a$ exceeds
$3/4$. By (12),
$$
       v^2-u^2\le(16/3)J^2 x^2,\qquad
       \frac{v+u}{2\omega}\le\frac{8}{3\eta^2}
$$
on a retained transition. The scattering bound in
the two cases together is
$(64/9)\max(1,\eta^{-4})/L\le (64/9)x$ since
$Lx\ge 2\pi$ and (10) holds. This proves the
finite estimates.

## Limit and cutoff

Repeat the [fixed-symbol argument](FILTER.md#fixed-symbol-limit).
The cutoff divided by $Jx$ tends to zero, but the
cutoff divided by $Jx^2$ diverges. Thus all
same-branch crossings with nonzero slope eventually
pass without attenuation, and higher-order zeros
do not pass. The estimates for other branches,
zero modes and blocked pairs remain valid. For a
forced particle in a gapless symbol $u=O(1/L)$,
and $u/\gamma$ stays bounded. In a gapped symbol
same-branch scattering costs $O(x^2)$ by grid
minimality and is eventually absent. On distinct
smooth branches the matrix element has an $O(x)$
overlap factor. The scattering contribution divided
by $x$ is then $O(1/(Lx\eta^2))=o(1)$, since the
denominator is at least $\sqrt{Lx}$ in (10) and
$(L/x)^{1/3}$ in (11). This proves the limits.

The sharp edge can be smoothed between $\gamma$
and $2\gamma$ by multiplying $1/\omega^2$ by
any factor between zero and one, zero below
$\gamma$ and one above $2\gamma$. The same
finite bounds and limits hold. More generally
one may multiply the cutoff by a fixed constant
$0<b<1$ at the cost of multiplying the scattering
constants by $b^{-4}$ in (10) or $b^{-3}$ in (11).
This tradeoff can be large.

Codex GPT-6, 2026-12-19. No independent review.

## Finite qubit example

Run `python3 plateau.py` with NumPy in under
one second. The [comparison](plateau.py) uses the
[exact XX transitions](QUBIT.md) in units $12L/m$
and checks the [forced Ising transition](KINK.md)
at $g=1/2$ on the next odd size. At $L=256,m=8$
the unfiltered XX value is 0.98170, the smooth
$\eta_0$ value is 0.03246 and (10) gives 0.98170.
All eight particle-hole transitions pass at full
weight. The odd Ising defect at $L=257$ is removed.
At $m=2$ none of the XX transitions pass on any
of the tested lengths. Thus the cutoff has to
be checked before interpreting a small measured
signal. [Output](plateau.txt).
