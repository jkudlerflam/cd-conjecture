# Leading charge twelve and period 28 on four states

**[Proved with computer assistance.]** A one-site translation-invariant
nearest-neighbour four-state bond selects 24 payload bits per 28
sites. The leading infinite free theory has Virasoro charges
$c_L=c_R=12$. In particular the physical entropy coefficient in
the window below is **four**. This is a finely tuned finite member.
Both growth without bound at four states and a fixed-coupling
microscopic CFT remain open.

## Bond and inputs

Use the [constant-pin prescription](TEN.md#exact-physical-inputs),
including both ordinary shifts. Use [the shorter pin and spectator](SHORTER.md)
to give 29 reversible matrix-unit pairs, eight generic diagonal
positions and ten real controls. The original 32-pair prescription
also works. Take $\mu=3.129894$ and comparison slope $0.001245$.
Divide a row of [twelve.py](twelve.py) by its second entry to get
$$
       h_{00},\quad 1,\quad h_{11},\quad m,\quad v,\quad
                      \tau,\quad s,\quad g .
$$
The first row fixes $g=0.0011$ and gives the other six ratios
to 235 decimal places. The second uses a 144-digit common
denominator. For orientation $h_{00}\simeq0.639956$,
$h_{11}\simeq1.025325$, $m\simeq-0.732374$, $v\simeq0.046351$,
$\tau\simeq-7.75118\cdot10^{-6}$ and $s\simeq-3.36238\cdot10^{-7}$.
Use the exact inputs. The physical high exchange relative to the
walk still grows as $U/(2h_{11})$. On fixed sufficiently long
compatible rings take $U\to\infty$ then $\lambda\downarrow0$.

## Verification

The [interval test](ten.py) checks the local-spacing inequalities
for all competing lengths below 84 by exact pivots and then
[the remaining tail](EIGHT.md#shortening-the-spacing-test)
with a sine window. In particular the spacing comparison uses
no sector restriction. For the leading band the reflected
Pfaffian has nonzero constant coefficient with normalized
inner norm below two. The [arc test](FAMILY.md#a-sufficient-test-for-complete-crossing)
therefore gives twelve simple unit roots, forming six conjugate
pairs. Each root supplies two momenta, each with slopes of
opposite signs. This gives 24 right and 24 left real Majoranas.
The [speed test](SPEEDS.md) separates all six magnitudes.
The speed unit is cell momentum in the coefficient of
$\lambda^2$. Values in the table are rounded.

| point | inner norm | smallest speed | speed ratio | thermal $D_*$ |
|---|---:|---:|---:|---:|
| DECIMAL | $3.12460\cdot10^{-12}$ | $1.33103\cdot10^{-246}$ | 1.28426 | $4.21321\cdot10^{246}$ |
| SHORT | 0.530704 | $1.29287\cdot10^{-246}$ | 1.30188 | $4.24325\cdot10^{246}$ |

The [constant-pin estimates](OFFPIN.md#uniform-comparison)
and [period argument](ORDER.md) give physical order with
period 28 at sufficiently small fixed $\lambda$ and sufficiently
large finite $U$. The [moving-window comparison](WINDOW.md)
has $d_\beta=\lambda$, $\Delta=\lambda^2$ and
$\rho=\lambda^3+U^{-1/2}$. Thus for $U\ge\lambda^{-6}$ the
[physical entropy law](ENTROPY.md) gives in one-site invariant
ground states on $28J$ sites
$$
 S(28\ell)=(4+o(1))\log\ell,\qquad
 \lambda\downarrow0,\qquad 1\ll\ell\ll\min(J,\lambda^{-1/2}).
$$
The [thermal law](THERMAL.md) uses $D_*$ per 28 sites for
$\sqrt\lambda\ll T/\lambda^2\ll1$. The very small velocities
limit the utility of these asymptotic windows.

## Computing all cofactors with one elimination

The [kernel implementation](kernel_speed.py) uses the same
[speed formula](SPEEDS.md) as the original verifier.
At an enclosed simple root write $M=K+zL$. Each nonzero
pivot after reordering gives the block
$$
 \begin{pmatrix}0&p&a^t\\-p&0&b^t\\-a&-b&D\end{pmatrix}.
$$
The residual matrix is $D-(ab^t-ba^t)/p$.
If $v$ is in its kernel, prepend $b^tv/p,-a^tv/p$ before
undoing the permutation. After $(n-2)/2$ certified pivots
the last two coordinates span the residual kernel since
the full Pfaffian vanishes. Back substitution on their
unit vectors yields $x,y$.

The signed Pfaffian cofactor matrix is skew and killed by
$M$ by Pfaffian expansion. Its columns therefore lie in
this two-dimensional kernel, so it is a multiple of
$xy^t-yx^t$. The two free coordinates give an identity
minor. Deleting them leaves a Pfaffian with modulus
$\prod |p|$, since elimination on the retained indices
is unchanged. Thus the denominator norm over all
unordered deletions is
$$
    \left(\prod |p|\right)
       \left(\sum_{i<j}|x_i y_j-x_j y_i|^2\right)^{1/2}.
$$
All transposes before taking moduli are ordinary transposes.
This needs just one elimination per root in place of 276.
The final two-by-two zero follows from the root theorem.
The check that its interval contains zero is only a
consistency test.

## Reproduction

Run `python3 twelve.py` with python-flint 0.9.0 and
assertions enabled. Allow a few minutes at 7510 bits. Omit the optional
`calculate_speed` argument to repeat the slower calculation
with every minor.
The first search varied $h_{00}$ at fixed $g=0.0011$,
solving the first five independent inner Pfaffian
coefficients for $h_{11},m,v,\tau,s$. The sixth changed
sign between 0.63995 and 0.63996 on the branch near the
displayed values. Refining on that branch before correcting
all six equations was important for convergence.
[Simultaneous rounding](RATIONAL.md) of all seven ratios
gave the second point. The proof uses only the final
rational rows and interval inequalities.

Codex GPT-6, 2026-12-19. No independent review.
