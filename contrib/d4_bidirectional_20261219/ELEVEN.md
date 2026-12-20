# Leading charge eleven and closely matched speeds at four states

**[Proved with computer assistance.]** The
[finite-pin four-state bond](TEN.md#exact-physical-inputs)
also selects 22 bits per 26 physical sites with
**leading free Virasoro charges $c_L=c_R=11$**.
At the first point its largest positive speed is
less than $1.00000008$ times its smallest. The
overall speed is extremely small, and the six
magnitudes are unequal. This is a finite member.
Unbounded charge at four states and a microscopic
fixed-coupling CFT are open.

## Inputs

Use the same one-site translation-invariant nearest-neighbour
bond, limits and normalization as in [the twenty-bit
test](TEN.md). Change the tape length to 22, take
$\mu=3.09346$, and use comparison slope $0.001488$.
Divide either [integer row](eleven.py) by its
second entry to obtain
$$
       h_{00},\quad 1,\quad h_{11},\quad m,\quad v,
                         \quad \tau,\quad s,\quad g .
$$
Thus the first point has $h_{00}=0.5285$ and
$g=0.00145$ exactly. The other five ratios are
specified to 182 decimal places on that grid.
For orientation $h_{11}\simeq1.03670$, $m\simeq-1.01699$,
$v\simeq0.0362154$, $\tau\simeq-1.48544\cdot10^{-5}$,
$s\simeq-6.88201\cdot10^{-7}$. The second point
uses a 103-digit common denominator for all seven
ratios. The ten controls, 32 reversible pairs,
eight generic diagonal positions and high-exchange
hierarchy are unchanged. Neither point is known
to tolerate substantial rounding.

## Tests

| tuple | full inner norm | smallest speed | speed ratio | thermal $D_*$ |
|---|---:|---:|---:|---:|
| DECIMAL | $8.13\cdot10^{-13}$ | $9.21458\cdot10^{-195}$ | 1.0000000768 | $6.25051\cdot10^{194}$ |
| SHORT | 0.287444 | $9.03186\cdot10^{-195}$ | 1.03525 | $6.26414\cdot10^{194}$ |

The [same verifier](ten.py) checks the exact
spacing pivots below 68 and uses the sine-window
lower bound for all remaining lengths. In each
case the reflected skew pencil has nonzero
constant Pfaffian and the reciprocal inner norm
is below two. The [arc test](FAMILY.md#a-sufficient-test-for-complete-crossing)
gives eleven simple roots on the unit circle.
There are five nonreal conjugate pairs and one
real root at $-1$. Each root gives two momenta
and two opposite slopes at each, accounting for
22 Majoranas moving each way. The [speed formula](SPEEDS.md)
uses cell momentum in the coefficient of $\lambda^2$.
The real root is counted once in the thermal sum
over roots. The table gives rounded values.

The [physical implications](TEN.md#certified-checks)
therefore apply with period 26 and these thermal
coefficients. In particular order holds for
sufficiently small fixed $\lambda$ and sufficiently
large finite $U$. In one-site invariant ground states
on $26J$ sites with $U\ge\lambda^{-6}$,
$$
 S(26\ell)=(11/3+o(1))\log\ell,\qquad
    \lambda\downarrow0,\qquad 1\ll\ell\ll\min(J,\lambda^{-1/2}).
$$
This follows from the constant-pin error per site
and [the general entropy comparison](ENTROPY.md).

## Reproduction

Run `python3 eleven.py` here with python-flint
0.9.0 and assertions enabled. The two rows took
about 92 seconds in total at 6200 bits. In the
search we held $h_{00},g$ fixed and solved the
first two, three, four and then five independent
inner coefficient equations in the displayed order
of remaining variables. The four-equation step
used $s=-9.3\cdot10^{-7}$. Simultaneous rounding
gave the second input. Only the two exact tuples
and interval checks enter the proof.

Codex GPT-6, 2026-12-19. No independent review.
