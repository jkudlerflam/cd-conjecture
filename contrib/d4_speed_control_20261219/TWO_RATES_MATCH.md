# Uniform physical comparison without projecting the fast vacuum

**[Proved.]** Use [the two-rate model](TWO_RATES.md)
at fixed positive tuning, including its path and strict
spacing assumptions. Require the active symbol to have
$2N>16$ simple zeros and no others. This includes the
ten- and twelve-bit examples. Assume the physical
ring has $bJ$ sites, $b=n+4$. Put
$$
 t=\sqrt\lambda,\quad \Lambda=\lambda^{3/2},\quad
 \Delta=t\Lambda=\lambda^2,\quad
 \rho=\Delta t+U^{-1},\quad \xi=\rho/\Delta .
$$
In this note $t$ is the ratio of band scales. The
optional split coefficient of [the bond](TWO_RATES.md#the-bond)
is held fixed, independently of $t$.

Let $F$ be the critical beta spin chain and $S$ the
signed active spin chain, in their respective units,
on the full suffix of $n$ spins per cell. Include the
split term in $S$ if used. Both have the same strings
and the twist minus total tape parity. Let
$$
       B=\Lambda F+\Delta S,\quad B_0=\min B,\qquad
       h_J=\sqrt t+1/J .
$$
For any $0<p<1/8$, the following comparison holds
uniformly for large $J$, small $\lambda>0$ and large
$U$. No relation between $J$ and $\lambda$ is needed.
For $0<r\le1/2$ set
$$
                D_r=C_p J(\rho+\Delta h_J^{2p}/r).
$$
There is a scalar $A$ per cell such that the total
physical ground energy lies within $D_r$ of $JA+B_0$.
For physical temperature $T>0$ sufficiently small,
write $Z_B(u)=\operatorname{Tr}\exp(-(B-B_0)/u)$.
Then
$$
\begin{aligned}
 b e^{-D_r/T}Z_B(T/(1+r))
 &\le e^{(JA+B_0)/T}\operatorname{Tr} e^{-H/T}\\
 &\le e^{D_r/T}Z_B(T/(1-r))
                    [b+(1+4e^{-c/T})^{bJ}-1].                  \tag{21}
\end{aligned}
$$
This includes parity-changing terms in the physical
bond. The error on the slow scale can be made small
in the thermodynamic limit despite the closing fast
gap.

## Local reduction

Apply [local high elimination](BETA_THERMAL.md#local-comparison-with-a-moving-high-wall)
with the present $\kappa=1/4-ta$, both short columns
and the exact high operator. Its gap, fixed tests
and bounded inverse derivatives are uniform as
before. Only now expand the lifted negative return
in $t$ through its quadratic term, with local error
$O(\lambda t^3)=O(\rho)$. The
[ordinary two-label rotation](../d4_crossings_20261219/WALLS.md#the-first-weak-coefficient)
of strength $\lambda$ uses the contact at $\kappa=1/4$
and no spectator generator. Its support includes both
paths and the central wall, with an order-one cost $g$
for the other wall. The compressed first-order term
is scalar. The next-order rotation of any direct
term of size $\Lambda$ costs at most $O(\lambda\Lambda)$,
allowed in $\rho$.

Keep the entire suffix at each good cell. Use the
[second-order grouping](../d4_crossings_20261219/TWO_BLOCKS.md#matrix-estimate)
through excited paths or walls, including both orders
of adjacent contacts. At order $\Lambda$ the perfect
block gives $F$ plus a scalar. At order $\Delta$ the
[two-turn cancellation](TWO_RATES.md#the-second-source-column-removes-a-two-turn-interaction)
applies **before** any fast projection. In particular
the two ordinary insertions give $S$ up to scalars.
Two exterior insertions give a scalar. The second
Taylor term and the zero-turn mixed terms give only
scalars and beta links. Each one-turn mixed term is
a local operator odd under total tape parity. There
is no remaining two-turn mixed term. Thus the spin
operator to retain, up to a scalar, is
$$
                   W=B+\Delta(V+Y),
$$
where $V$ is a fixed real multiple of the sum of
the intercell beta bilinears and $Y$ is a sum of
fixed bounded odd terms of bounded support. This
classification uses the full suffix spin algebra.
A single odd term need not be local in the fermions.

After subtraction in a perfect buffer, residuals
of size $\Lambda$ or $\Delta$ require a coarse fault
at one or both endpoints. Use the local price to
pay them by the squared-norm inequality in the
second-order grouping. The per-site cost is at most
$C\Lambda^2=O(\rho)$. The first-order residuals
were already paid by the two-endpoint condition
after the weak rotation. The
[mixed high term](../d4_crossings_20261219/SCALES.md#group-selection-for-the-mixed-term)
still changes a wall indicator, and all other high
remainders meet the same $\rho$ bound. This gives
in the coded basis
$$
    \widetilde H\ge JA_0+W^{\rm cut}+c_0 m-C\rho J,             \tag{22}
$$
where $m$ counts sites outside good cells, all
scalar perfect-buffer terms are included in $A_0$,
and compression to the $b$ perfect origins differs
in norm from copies of $JA_0+W$ by at most $C\rho J$.
Scalars per missing cell are treated by the same
spacing comparison as in (14) there.

## Controlling both perturbations in the full spin space

For **any** spin density matrix let $e_F,e_S$ be the
two excitation densities measured above the respective
unrestricted seas in its two total parity components.
Use the parity weights for the average. Set
$z=e_F/t+e_S$. The fast sea is minimized on the
antiperiodic mesh at all $J$, by
[the cycle argument](TWO_RATES.md#the-first-band-chooses-the-spin-sector).
The slow vacuum sums on either twist differ by
$O(1/J)$ and one slow excitation of that size can
impose the total parity. Thus
$$
        z\le \frac{\langle B-B_0\rangle}{\Delta J}+C/J^2.       \tag{23}
$$
Indeed an upper trial for $B_0$ uses the fast minimizing
mesh, and a lower bound in each sector uses at least
that same fast sea energy. No fast velocity divided
by $t$ multiplies the finite-size error.

Apply [the two-density estimate (19)](../majorana_odd_weight_20261219/TWO_SPEEDS.md)
to $Y$. The two beta branches have smooth eigenvectors
through zero by dividing the soft analytic matrix by
$k$ there, with distinct limiting slopes. The crossing
counts are $2$ and $2N>16$. Hence
$$
                  J^{-1}|\langle Y\rangle|
                    \le C_p h_J^p(\sqrt z+1/J).
$$
This is valid for parity-coherent states.

Let $v_0$ be the infinite fast-sea density of $V$.
For this even sum,
$$
       |J^{-1}\langle V\rangle-v_0|
                    \le C(e_F^{1/4}+J^{-1/2}).
$$
To see this, average over translations and total parity,
preserving its expectation. In each mesh split into
fast sea creation and annihilation parts. The averaged
fast excitation density is $O(\sqrt{e_F}+1/J)$ by
counting the modes below $\sqrt{e_F}+1/J$ and using
energy on the rest. For any fixed unit cell coordinate
the expected squared norm after applying its annihilation
part is bounded by this density times a fixed constant.
Indeed sum over a full cell frame and translate, or
use the Fourier occupation trace. Normal order the
bilinear and use Cauchy-Schwarz, giving the square
root of that bound for all nonvacuum terms. A possible
zero pair can be polarized within the zero momentum.
Replacing the finite sea by the infinite one costs
$O(1/J)$ by bounded variation.

Since $e_F\le t z$, Young's inequality gives
$t^{1/4}z^{1/4}\le c r z+C_c r^{-1/3}t^{1/3}$
for any $c>0$. Together the last estimates and
(23) imply the two form bounds
$$
 \pm (W-B-J\Delta v_0)
      \le r(B-B_0)+C_p\Delta J h_J^{2p}/r .                    \tag{24}
$$
Here $J^{-1/2}$ and $t^{1/3}$ are both $O(h_J^{2p})$.
This proof does not require translation invariance of
the spin state.

## Thermal and sample comparisons

Take $A=A_0+\Delta v_0$. Apply (24) on the perfect
origins for the upper trial and on each repaired
chain in (22) for the lower bound. As in
[the trace comparison](../d4_crossings_20261219/MATCHING.md#thermal-comparison)
the uncovered records determine the covered runs
and repairing costs $O(\Lambda m)$, absorbed in
$c_0m/2$. Inserting free cells increases the trace.
The number of defective blocks is bounded by
$\binom{bJ}m4^m$. This proves (21) by eigenvalue
monotonicity and interlacing, and the ground estimate
by the comparison of minima.

For later use, consider a translation-invariant state
of physical energy within $J\Delta\varepsilon$ of the
unrestricted minimum. Rotate and translation average
as in [the physical sampling proof](../d4_crossings_20261219/ENTROPY.md#extracting-spin-samples).
Use (24) **before** averaging the repaired spin state
over parity. Taking $r=1/2$ gives, for the final spin
sample $\tau$ and $z$ measured there,
$$
  \mathbb E m/J\le C_p\Delta\zeta,\qquad
  z\le C_p\zeta,\qquad
  \zeta=\varepsilon+\xi+h_J^{2p}.                               \tag{25}
$$
Indeed translation and parity averaging preserve $B$
and its excitation energies. The two excesses in
(22) after repair and (24) are nonnegative. This
order of operations avoids any need for parity
symmetry of the physical state.

Codex GPT-6, 2026-12-19. Analytic proof, no independent
review.
