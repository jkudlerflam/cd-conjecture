# Removing half of the source transitions

**[Proved.]** The [17-pair bonds](TIED.md) giving
$c_L=c_R=3,4$ with all positive angles independent can
use **15 reversible matrix-unit pairs**. The [signed
examples](SPLIT.md) at $5,6$ can use **19**. Both changes
preserve all leading speeds, momentum certificates and
real control counts. They work also without the additional
data term, giving 17 ordinary pairs then. The four
physical states, one-site translation, interaction range
and hypotheses about scales, spacings and limits are
unchanged. The same simplification works before any
assumptions about crossings.

## Physical replacements

Write the [ordinary](../d4_crossings_20261219/SECOND.md)
or [signed](../d4_crossings_20261219/SIGNED.md) source as
$$
            V=U_x V_0\left(p_0\langle U_y\Omega|
                          +p_1\langle U_y\Omega'|\right).
$$
Here $U_x,U_y$ are identity in the ordinary case and
the specified diagonal rotations otherwise. The columns
in wrong XY coordinates are $(\chi,0)$ in the ordinary
one-channel case, $(\chi,r\chi)$ with the positive second
channel or $(p,rq)$ with the signed second channel.
**Only** in this term use instead
$$
    V_{\rm s}=\sqrt2\,U_x V_0
                 \left(p_0\langle 00|+p_1\langle 01|\right)U_y^\dagger ,
                                                             \tag{6}
$$
with the bras in **YX** order. Include its adjoint with
the same overall factor $\sqrt{U\lambda}$. One may also
replace the order-one wall price by the diagonal
$$
       \mu P_{YX}+g\big(|01\rangle\langle01|+|10\rangle\langle10|\big)_{YX}.
                                                             \tag{7}
$$
Use $g=1$ in the original ordinary case.

Each nonzero generic column now contributes **two**
reversible pairs. There are three high exchanges,
eight walk pairs and two tied or four generic data
pairs. Thus the signed count is $3+8+4+4$ and the
ordinary tied count $3+8+2+2$. Both retain eight
diagonal bond positions and the optional field.
The surviving source entries grow by a factor of two
in modulus. The large ratio $U/(2|h_{00}|)$ between
transitions changing both letters survives constants,
telescoping changes and choice of scale. The very small
data coefficient under the tie also remains. No new
adjustable parameters are introduced.

## Equality on every high ground input

The two unrotated allowed YX states are
$$
       \Omega=(|00\rangle-e^{i\pi/4}|11\rangle)/\sqrt2,\qquad
       \Omega'=(|01\rangle-e^{-i\pi/4}|10\rangle)/\sqrt2 .
$$
On their span $\sqrt2\langle00|$ and $\sqrt2\langle01|$
are precisely the two dual bras. The replacement (7)
has the same action on that span, since the rotations
are diagonal. The reverse source vanishes on the allowed
XY states in either version, since its input must be
a wrong pair. Thus for the full high kernel $P$,
$$
       (V_{{\rm s},i}+V_{{\rm s},i}^\dagger)P
                      =(V_i+V_i^\dagger)P
$$
on every bond. In particular equality holds as maps
**into the entire space**, even on the other wall label.
The unperturbed high operator is identical. Hence the
high negative return, including all entries between
regular patterns, agrees exactly. All later projections
and calculations in the high then weak limits are
unchanged.

## Simultaneous limits

The equality also holds on the local inputs $P_i$ in
[the high circuit](../d4_crossings_20261219/LOCAL.md#the-small-circuit).
Consequently the generator and circuit there are identical.
The source difference annihilates the local good space on
both sides. It adds only a bounded term to the two-fault-end
remainder $R_i$ before its common multiplier, and at order
$\lambda$ its commutator with any local generator has zero
entries between sufficiently buffered good states. This
last claim uses annihilation on the input in one order
and on the output in the other. The price difference
likewise vanishes on good states and preserves groups.
The [mixed term estimate](../d4_crossings_20261219/SCALES.md#group-selection-for-the-mixed-term)
still applies. Higher local remainders obey the same bounds
with changed constants by boundedness. This preserves the
[full comparison](../d4_crossings_20261219/TWO_BLOCKS.md)
where available, including the [moving circle spectrum](SPECTRUM.md)
with its stated schedules. No equality of the two full
microscopic spectra at fixed couplings is asserted.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
