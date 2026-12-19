# Certifying the six slopes

**[Proved, computer-assisted.]** Use the [exact tuning
equations](README.md#fourth-order-chain-and-tuning) for
each $0.0145\le p\le0.016$. Throughout that interval they
have a solution with $0.319<q<0.321$ and give six linear
modes at leading order. The $p$ interval is along a tuned
family. Independent variations of $q,g_3,g_4$ are not
covered.

## Quantities evaluated

Use [(4)](REDUCTION.md#exact-finite-prescription) for two
and three gaps. For the intercell test we may set $g_3=g_4=0$
in $M_4$, since $S,T$ give only on-cell terms. The omitted
$e_2 P_0$ in $Q$ is killed by $R$. Index the ordered
inactive Majoranas starting at zero. For each complete
placement take normalized trace against $i x_j x_k$ with
indices
$$
 (1,2),\ (1,4),\ (1,3),\ (0,2),\ (0,3)
$$
shifted by twice the starting gap index. Add placements
and subtract the two-gap results from the three-gap ones.
The following enclosures give $B,C,D,F,H'$ with **absolute
error less than 0.002** per entry.

| $p$ | $q$ | $B$ | $C$ | $D$ | $F$ | $H'$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0 | −329.253 | −40.283 | 0 | 0 | 0 |
| 1/64 | 0 | −329.562 | −40.283 | 0 | 0 | 3.495 |
| 1/64 | 1 | 2924.632 | −40.283 | −186.429 | −88.074 | 3.495 |

For the actual test keep the [unrounded interval
values](bounds.txt). The only intercell monomials are from
four hops, two hops with two insertions of the field or
$XX$, and two hops with the term proportional to $p^2$.
By the [antiunitary sign](REDUCTION.md#no-third-order-link),
$B,H'$ are affine in $(p^2,q^2)$ and $D,F$ proportional to
$pq$. Only four hops reach $C$. These statements also hold
for the energy-shift terms by expanding them in the same
variables. Thus three input rows suffice. In particular
$B-H'$ has negative constant term at fixed $p$ and strictly
positive $q^2$ coefficient in the tested range.

## Residual proof

[The script](bounds.py) uses complex balls at 106 bits.
The even four-spin spectrum and eigenvector are enclosed
by ball diagonalization. Applying the inactive $x_2$
gives the odd partner. The separation from the rest
is above $0.27$. At each nonzero displacement the sum
of the gap ground energies minus the original energy
exceeds $0.002$, by [the positive path frequencies](../d3_flat_wall_20261219/AXIAL.md#factorization)
for lengths two through six.

Let $P=P_0 P_0^\dagger$ on the original layout, zero
elsewhere. Given a source approximation $F$ with Frobenius
error $h$, the trial $v$ for the reduced inverse applied
to the true source has error at most
$$
        \frac{\|(H_0-E_0+P)v-(I-P)F\|_F+h}
             {\text{verified separation}} .
$$
This is the only use of the [floating-point
solves](../d3_flat_wall_20261219/moves.py). The residual
is computed independently by bit permutations, diagonal
fields, gap shifts and projection. At the first solve
$h=0$, with source rounding included in the balls.
If $r_s$ bounds the result error at displacement $s$,
the error in $e_2$ is bounded by summing
$\|(U P_0)_s\|_F r_s$. For the second solve bound the
source error by adding $r_s$ from each incoming hop and
$(4r p+3r|q|+|e_1|)r_s$ for the diagonal spin action
in a cluster of $r$ gaps. The number of spin bonds is
$3r$ at every displacement.

For $X^\dagger G X$ the error on a block with trial $v$
and error $r_s$ is at most
$r_s(2\|v\|_F+r_s)(|e_2|+4r p^2)$. For $Q^\dagger R Q$,
with trial source $F$, solution $v$ and errors $h,r_s'$
respectively, use $h\|v\|_F+(\|F\|_F+h)r_s'$. Sum the
block errors. Normalized trace against a Majorana pair
is contractive in Frobenius norm. Include the full
error for each placement before subtraction.

## Slopes

Subdivide the $p$ interval into 128 closed equal pieces
and evaluate the formulas including the positive square
root for $q$. Throughout, $D,F,C<0$, $H'>0$ and
$$
          -1<x_*=\frac{DF-C^2-(H')^2}{2CH'}<1 .
$$
The slopes at $0,\pi$ and at each of the two interior
zeros are respectively
$$
 \begin{aligned}
  &-2(F+D\pm\sqrt{(F-D)^2+4(H'+C)^2}),\\
  & 2(F+D\pm\sqrt{(F-D)^2+4(H'-C)^2}),\\
  &-8CH'(1-x_*^2)/(D+F).
 \end{aligned}
$$
This follows by diagonalizing the first derivative at
the endpoints, and using determinant derivative over
trace in the interior. The verified signs are $+,+$,
$-,+$ and $-,-$. At $p=1/64$ the respective values to
within $0.01$ are $335.68,15.59,-361.71,10.44,-12.49,-12.49$.
These are spin velocities in the units of (2), before
multiplying by $5t^4$ for physical length and energy.

Codex GPT-6, 2026-12-19. No independent review.
Run `python3 bounds.py` with [the listed libraries](requirements.txt).
Allow about 15 seconds. [Output](bounds.txt).
