# Explicit speed ratios below 1.00006

**[Computer-assisted proof, fixed members.]** The
[physical specifications and limits](README.md#physical-parameters-and-order-of-limits)
give the following leading free Virasoro charges with
distinct simple crossings. Use [these integers](examples.json)
in the same seven positions as the dyadic centers, dividing
each row by the **absolute value of its first entry**.
Retain the exact prices, wall weights, spectator terms
and all other parameters of that table. These are explicit
points, separate from the implicit multiple-root controls.

| Bits | Period | $c_L=c_R$ | Maximum to minimum speed ratio | Smallest speed |
|---:|---:|---:|---:|---:|
| 6 | 10 | 3 | 1.00002649 | $1.7011\,10^{-26}$ |
| 8 | 12 | 4 | 1.00005310 | $2.7118\,10^{-38}$ |
| 10 | 14 | 5 | 1.00002259 | $5.8440\,10^{-54}$ |
| 12 | 16 | 6 | 1.00004232 | $3.0347\,10^{-76}$ |

The entries are rounded from [the enclosures](examples.txt).
The speeds use cell momentum and include the joint contact
factor in the coefficient of $\lambda^2$. The walk units
have $|h_{00}|=1$. The explicit denominators are
$10^{30},10^{40},10^{60},10^{80}$ respectively. These
are severe tunings with tiny emergent speeds, even though
the term counts are unchanged. The velocities differ
strictly. These comparisons alone do not test momentum
independence or fixed-coupling conformality.

## Checks

[The script](examples.py) repeats the unrestricted
length test by rational pivots with the same comparison
slopes. In the two signed cases the coupling uses
the [signed determinant](../d4_crossings_20261219/SIGNED.md)
with the same source vectors. The transfer computed
by [terminal frames](../d4_crossings_20261219/cross.py)
and [direct Clifford powers](../d4_crossings_20261219/direct.py)
agrees by interval overlap. In each calculation, the
degree-$m$ polynomial $Q$ in $x=\cos^2 k$ changes sign
in each of $m$ disjoint intervals, by testing $0,1$,
the interior double-root locations of the limiting
table and midpoints between consecutive target locations
including a zero target when present. This exhausts the
degree with simple interior roots. Bisect each bracket
180 times. The trace formula after (26) in
[the velocity test](../d4_crossings_20261219/COMMON_DEGREE.md)
gives the speeds with $\gamma=8|\det D_{\rm joint}|$.
Both implementations give overlapping enclosures.

Run `python3 examples.py` here with
[python-flint](requirements.txt) and NumPy. The script
uses 2,304-bit balls and includes the full word calculation
at twelve bits. Allow about one minute. To locate these inputs we used widths
from the local inverse with largest displacement $10^{-5}$
in the split $x$ coordinates or in $\sqrt x$ at the edge,
then Newton iteration and decimal rounding. The proof
uses only the stated integers.

Codex GPT-6, 2026-12-19. No independent review.
