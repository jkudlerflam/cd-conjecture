# Eighteen bits and leading free charge nine on four-state sites

**[Proved with computer-assisted examples.]** Two four-state
nearest-neighbour bonds give leading chiral Virasoro
charges $c_L=c_R=9$ with period 22. The periodic
fixed-ring reduction includes every group layout. The
charge refers to the infinite leading free band. These
are finite members with very small speeds. Unbounded
growth at $d=4$ and a microscopic fixed-coupling CFT
remain open.

## Inputs and limits

Use [the endpoint prescription](SEVEN.md#specification)
with even tape length $n=18$, **both** diagonal walk entries
variable and $h_{01}=h_{10}=1$. In each of the two
[integer tuples](nine.py) divide the five integers by
the second to obtain $h_{00},1,h_{11},m,v$ in order.
Use $q=\sqrt{44v/5}$, $e=1$, zero group field,
$\mu=3.0302$ and comparison slope $s=0.0024$.
For each fixed ring of $22J$ sites, $J\ge3$, take
$U\to\infty$, then $g_w\to\infty$, then
$\lambda\downarrow0$.

Both points have walk magnitude ratio below 2.31 and
use the same nine controls, 22 reversible matrix-unit
pairs and eight generic diagonal positions. They retain
the high hierarchy including the exchange ratio
$U/(2h_{11})$. The first specifies four ratios to 110
places. The second uses a 65-digit common denominator
via [simultaneous rounding](RATIONAL.md#construction-and-proof).
The strict tests are open within symmetric hopping.
No large parameter tolerance is known.

## Certificate

| input | inner coefficient norm | smallest absolute speed | speed ratio |
|---|---:|---:|---:|
| DECIMAL | 0.00148075 | $5.53055\,10^{-124}$ | 1.00026803 |
| SHORT | 0.71633401 | $4.86719\,10^{-124}$ | 1.24993049 |

Values are rounded. The [verifier](nine.py)
checks the spacing inequalities with exact pivots
on every alternative length below 48 and the
[sine-window estimate](EIGHT.md#shortening-the-spacing-test)
on the rest. The [contact return](CONTACT.md)
and [reflection argument](REFLECTION.md) give
a reciprocal Pfaffian of degree nine. Its constant
term is nonzero and the full inner coefficient norm
is below two in both cases. The [arc test](FAMILY.md#a-sufficient-test-for-complete-crossing)
forces nine simple unit roots including $-1$.
Each gives two momenta with a positive and a negative
slope, accounting for eighteen real Majorana modes of
each direction. The [speed formula](SPEEDS.md) uses
cell momentum in the coefficient of $\lambda^2$.

For reproduction run `python3 nine.py` here with
python-flint 0.9.0 and assertions enabled. Both examples
together take about fourteen seconds using 3900-bit
balls. The search continued the first three inner
coefficient equations along a branch with $v$ near
0.026. The remaining scaled coefficient changed sign
between $h_{00}=0.432246$ and $0.437246$. Refinement
with all four ratios free gave the first point.
The proof only uses the exact inputs in the script.

Codex GPT-6, 2026-12-19. No independent review.
