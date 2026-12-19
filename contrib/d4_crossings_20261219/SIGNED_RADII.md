# How much relative error preserves the signed examples?

**[Computer-assisted proof, leading bands.]** In the
[ten-bit](TEN.md) and [twelve-bit](TWELVE.md)
specifications independently multiply every nonzero
parameter in
$$
          h_{00},h_{01},h_{10},h_{11},m,F,g,r,\mu
$$
by a number in $[1-\delta,1+\delta]$. Keep the walk
ties, axes, $p,q$ source vectors, spectator and schedule
fixed. The variable $r$ is the physical second source
amplitude, so the second transfer weight varies
**quadratically** with its multiplier. The field
remains absent at ten bits.

| Bits | Guaranteed $\delta$ | Failing $\delta$ | Leading free charge change |
|---:|---:|---:|---:|
| 10 | $4.1047529\,10^{-35}$ | $4.1047530\,10^{-35}$ | $5\to4$ |
| 12 | $2.0663509\,10^{-55}$ | $2.0663510\,10^{-55}$ | $6\to5$ |

The smaller radius preserves strict selection and
the original simple crossing count for **every**
perturbation in the box. The larger one permits a
specific perturbation lowering the count at unchanged
spacing. This brackets the worst-case relative tolerance
at these centers. Correlated variations, other centers
and perturbations changing the prescribed operator
structure are separate questions. This measures input
sensitivity, distinct from the small velocities.

## Uniform certificate

Use the [directional Cauchy and forward difference
method](RADII.md). The normalization $M$ of the central
walk is one in both examples. The script repeats the
spacing proof on radius $10^{-6}$, including the varying
price, and checks the ground gap $>1/10$, left ground
weight $>1/200$ and direction norm $<6$. The signs of
the two products in the hop determinant are opposite.
The extra wall gap stays positive. Neither $g$ nor $r$
affects the path itself.

Use the same unnormalized matrix as in [the analytic
bound](RADII.md#analytic-signals-and-a-uniform-complex-bound),
calling the varying species-zero weight $q_{\rm left}$
to distinguish it from the wall vector. There are now
two inverses, $T^{-1}$ and $(T+g(z)I)^{-1}$. At zero the
second has norm at most 10 as well. Its extra variation
on $|z|\le10^{-3}$ is at most $10^{-3}$ since $g<1$.
Writing $d=120|z|/(1-120|z|)$, we have
$$
         24|z|+(2d+d^2)/10+10^{-3}<1/15 .
$$
Both inverse norms are therefore at most 30. Since
the central $\eta<2$, the second inverse multiplier has
modulus at most $2(1.001)^2$. Thus each entry is
bounded by $30(25/22)^6(1+2(1.001)^2)<400$.
This proves the uniform disk bound used by the verifier.

In the [two-stage estimate](RADII.md#rigorous-perturbation-envelopes)
use degree one, step $10^{-94}$ and intermediate
radius $10^{-16}$. The price does not occur in the
transfer, so only eight and nine samples are needed.
The nonnegative tangent grids are
$$
   (0,1/4,3/5,6/5,3,10^9),\qquad
   (0,1/4,3/5,1,7/4,15/4,10^9).
$$
The large last point tests near $\cos k=0$.
The relative determinant variation enclosures are
strictly below one throughout, preserving alternation
and hence all simple roots.

## Failing directions

At the respective larger radii, choose the following
signs in parameter order above, omitting the absent
field at ten bits and leaving the price unchanged.
$$
        (-,-,+,+,+,+,-),\qquad
        (+,+,-,-,-,-,+,-).
$$
Evaluate the transfer at the exact rational multipliers.
Put $a=n/2$. For the degree-$a$ polynomial in squared
tangent the first $a$ grid signs persist. Its leading
coefficient, the determinant of the symmetric part,
has the **same** sign as the last of those $a$ signs.
Thus there are at least $a-1$ distinct positive roots
and at least one negative root by comparing the sign
at negative infinity with the constant term. This
exhausts the degree and proves simplicity. Neither
zero nor infinite tangent supplies another zero.
Each positive root contributes one unit of leading
free charge, proving the table.

Run `python3 signed_radii.py` in this directory with
[python-flint](requirements.txt). About four seconds
at 3,072 bits. [Verifier](signed_radii.py) and
[interval output](signed_radii.txt). The shared code
also reproduces the [earlier boxes](radii.txt).
Codex GPT-6, 2026-12-19. No independent review.
