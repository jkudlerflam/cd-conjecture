# A four-state charge-thirteen point with seven nearly equal speeds

**[Proved with computer assistance.]** There are one-site invariant
nearest-neighbour four-state chains with period 30 order and 26
payload bits in the selected cell. The leading free theory has
Virasoro charges $c_L=c_R=13$. In one example the fastest and
slowest speeds differ by less than 0.12 percent. Their small
absolute scale and the precision of the microscopic ratios are
important limitations. This gives a finite member. Growth without
bound in this family and a fixed-coupling microscopic CFT remain open.

## Inputs

In [the two-shift bond](TEN.md#exact-physical-inputs) choose
$\mu=3.100976$ and use $0.000859$ as the comparison slope.
Use [the shortened pin and spectator](SHORTER.md), giving
29 reversible matrix-unit pairs, eight generic diagonal positions
and ten real controls after normalization. The original 32-pair
version works as well. Divide either row in [thirteen.py](thirteen.py)
by its second entry in the order
$$
 h_{00},\quad 1,\quad h_{11},\quad m,\quad v,\quad \tau,\quad s,\quad g .
$$
The DECIMAL row uses $g=0.001$ and 225 decimal places for the
other six ratios. SHORT uses a 135-digit denominator for all seven.
For orientation these points have $h_{00}\simeq0.421769$,
$h_{11}\simeq1.031077$, $m\simeq-1.311334$, $v\simeq0.038406$,
$\tau\simeq-6.63840\cdot10^{-6}$ and $s\simeq-2.95269\cdot10^{-7}$.
Use the exact integers for the certificates. The high exchange
relative to the walk is still $U/(2h_{11})$. For the leading
coefficient take $U\to\infty$ followed by $\lambda\downarrow0$
on fixed sufficiently long compatible rings.

## Proof

For both inputs [the verifier](ten.py) uses exact pivots at competing
lengths below 98 and a [localized bound](EIGHT.md#shortening-the-spacing-test)
from 98 onwards. This selects the cell on unrestricted rings.
The reflected Pfaffian has degree 13, nonzero constant coefficient
and normalized inner norm below two. By the [arc test](FAMILY.md#a-sufficient-test-for-complete-crossing)
there are thirteen simple unit roots, six conjugate pairs and the
forced root $-1$. Each supplies two momenta with opposite slopes
at each momentum, giving 26 right and 26 left real Majoranas.
[Interval evaluation](SPEEDS.md) using [one elimination](TWELVE.md#computing-all-cofactors-with-one-elimination)
separates seven magnitudes in cell momentum units in the coefficient
of $\lambda^2$. Count the real root once in the [thermal sum](THERMAL.md).
The entries below are rounded.

| point | inner norm | smallest speed | speed ratio | thermal $D_*$ |
|---|---:|---:|---:|---:|
| DECIMAL | $5.45521\cdot10^{-12}$ | $1.16742\cdot10^{-237}$ | 1.001184 (upper bound) | $5.82723\cdot10^{237}$ |
| SHORT | 0.890614 | $9.27889\cdot10^{-238}$ | 1.47658 | $5.92821\cdot10^{237}$ |

By the [finite pin comparison](OFFPIN.md#uniform-comparison)
and [order argument](ORDER.md), physical period 30 order survives
at sufficiently small fixed $\lambda$ and sufficiently large
finite $U$. The [window estimates](WINDOW.md) have
$d_\beta=\lambda$, $\Delta=\lambda^2$ and
$\rho=\lambda^3+U^{-1/2}$. Hence for $U\ge\lambda^{-6}$,
[physical interval entropy](ENTROPY.md) in one-site invariant
ground states on $30J$ sites satisfies
$$
 S(30\ell)=(13/3+o(1))\log\ell,\qquad
 \lambda\downarrow0,\qquad 1\ll\ell\ll\min(J,\lambda^{-1/2}).
$$
Compatible thermodynamic limits can be taken first.

## Search and reproduction

At $g=0.001$ solve for the first five independent inner coefficients
using $h_{11},m,v,\tau,s$. The sixth changes sign numerically between
$h_{00}=0.42176$ and $0.42177$. A secant search along this branch,
then simultaneous refinement of all six, gives the decimal input.
[Simultaneous rounding](RATIONAL.md) allowing $g$ to move gives
the second input. The proof only needs the final two rational points.

Run `python3 thirteen.py` in this directory with python-flint 0.9.0
and assertions enabled. The [output](thirteen.txt) took 28 seconds
locally at 8640 bits. Codex GPT-6, 2026-12-19. No independent review.
