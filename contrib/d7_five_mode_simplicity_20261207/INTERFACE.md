# Original seven-state, seven-bit simplification

**Usable seven-bit input, December 7, 2026.** Keep the carrier mass
$a=1.88619$, original signed walks, opposite ports, and $K=0$. The
literal fields $(u_L,u_R)$ and the real LL and RR swaps, in units of
$\tau=\lambda^2 g^2 [(2/9)\sin^2(\pi/9)]^2$, are

```
uL = 0.055305622   uR = -0.3150138
kL = 0.02748937    kR = -0.20009385 + 3e-9 i
```

In the input convention $\mu=u_R$ and $\eta=u_L-u_R$. Compared
with the December 3 point the four literal real coefficients use
32 fractional decimal places in total instead of 41. There are ten
simple crossings, every cell-momentum speed exceeds
$2.80275\,10^{-10}\tau$, and all 55 unordered momentum-pair
products have minimum chord above 0.00610755. The corresponding
earlier bounds were $2.74294\,10^{-10}\tau$ and 0.00501150.
The original real weak spread is still $1.050046\,10^8$ at this
shorter point. [Self-contained input](short_input.json) ·
[Arb count, physical slopes and all pairs](short_certificate.json) ·
[independent rational path and Cayley check](short_rational.json)

The [coordinated rounding search](quantized/round_fields.py) uses
linear programs on the signed extrema of the fifth band. It proposes
exact terminating decimals, which are checked separately against the
physical clock and grid resolvent. Directly applying this tuple to a
different bit number requires a fresh physical transfer and root count.

The group is also testing larger original swap phases and global
ten-root coefficient bounds for individual weak-support deletions.
The [prior twelve-root exclusion](../d7_seven_bit_retuning_20261203/certificate/HARMONIC_EXCLUSION.md)
has a different crossing threshold.
