# Independent angles with the two-amplitude wall

**[Computer-assisted proof, leading bands.]** Take the
[short source with Pauli eigenstates](QUARTER.md) at
$n=8,10,12$. Use the same physical prices, spectator
schedules and limits, replacing the dyadic rows by the
[integer rows](quarter_split.json) divided by their first
entry. At eight bits use the [late tie](TIED.md). Add
[term (3)](SPLIT.md#literal-extra-term) in every case
with $T=-2(-1)^{n/2}d_p$ using the new determinant,
$t=1/(1+b\,10^a)$ and the integers below. In the tied
case use the combined term only once.

| $n$ | $a$ | $b$ | reversible pairs | minimum speed | speed ratio |
|---:|---:|---:|---:|---:|---:|
| 8 | 43 | 2662481 | 15 | $8.7132\,10^{-40}$ | 1.00005344 |
| 10 | 61 | 19994501 | 19 | $7.3420\,10^{-56}$ | 1.00002259 |
| 12 | 78 | 12740509 | 19 | $9.1148\,10^{-78}$ | 1.00004233 |

The speeds are rounded in the coefficient of $\lambda^2$,
using cell momentum. At each point all $n$ positive angles
are rationally independent with $\pi$, all $2n$ signed
crossings are simple and $c_L=c_R=n/2$. The count in the
table is in addition to eight diagonal bond positions
and the group field if present. The free coordinates in
the [inverse table](QUARTER.md#simpler-controls-at-charges-four-through-six)
plus two scales and $t$ give $n/2+3$ real controls with
the tabulated prices fixed. At eight bits $h_{10}=-1$,
at ten bits there is no field, and at both ten and twelve
the source ratio is two. The small $t$ and severe velocity
scale limit practical robustness.

## Verification

The [check](quarter_split.py) tests the spacing slopes,
and compares the transfer in the path spectral and Bézout
calculations. It verifies the $n$ simple roots and speeds by
[the real polynomial brackets](SPLIT.md#polynomial-certificate).
The [output](quarter_split.txt) then gives an irreducible path
reduction, the two transitivity tests and the two-pair inversion
at each length. These are exactly the hypotheses in
[the independence proof](INDEPENDENT.md). In particular
the phase factors in the physical source do not enter
the ground field in that calculation. The weight is the
rational ratio given by the joint determinants.

The same output tests the [angle derivatives](METRIC.md)
in $t$. Their determinants in the finite field bases
are 156, 172 and 117 modulo 167, 311 and 263 respectively.
Thus the same momentum collision exponent $n/(n+2)$
holds almost everywhere on the corresponding simple
arcs and in the boxes of free controls, including the
arbitrarily small speed spread construction. For the
box extension, the three rational rows are within
$10^{-14}$ of the respective dyadic centers in the free
coordinates as checked by the program. The other
coordinates coincide. Thus the derivative numerator
is nonzero somewhere on each connected analytic box.
At the exact rational parameters we use the fixed
$K/J$ separation assertion, with no claim of the
almost-everywhere exponent there.

Run `python3 quarter_split.py` here with
[the dependencies](requirements.txt), about 12 seconds.
Codex GPT-6, 2026-12-19. No independent review.
