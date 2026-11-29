# Which sparse controls can reach six or eight crossings?

On the original equal-walk seven-state bond let
$h(k)=M+zT+z^{-1}T^t$, $z=e^{ik}$. For $n$ flavours write
$P(z)=\det(Tz^2+Mz+T^t)/\det T$. Each hopping considered here is
invertible, as checked by rational intervals. If all $2n$ roots of this
monic polynomial lie on the unit circle, its coefficients of degrees
$2n-1$ and $2n-2$ have magnitudes at most $2n$ and
$\binom{2n}{2}$. These are the elementary symmetric functions of its
roots. The test allows coincidences and already rules out some sparse
choices before a slope or pair-sum test.

Use no data fields. Let $xX+iyY=T^{-1}M$, where $X$ is the real-swap
direction premultiplied by $T^{-1}$ and $Y$ is the antisymmetric
imaginary-swap direction premultiplied by $T^{-1}$. Both are real
matrices. The real scales $x,y$ can vary independently and without bound.
Expanding $\det(I+T^{-1}M/z+T^{-1}T^t/z^2)$ gives

$$
a_{2n-1}=x\,\mathrm{tr} X+iy\,\mathrm{tr}Y,\quad
\Re a_{2n-2}=b+x^2 e_2(X)-y^2 e_2(Y),
\qquad b=\mathrm{tr}(T^{-1}T^t).
$$

Here $e_2$ sums the principal two-by-two minors. The mixed term is
imaginary. All tabulated traces are bounded away from zero. The first
coefficient forces $|x|\le 2n/|\mathrm{tr}X|$ and
$|y|\le2n/|\mathrm{tr}Y|$. Substitute these caps in the second
coefficient and use the reverse triangle inequality. The integers below
round the resulting rigorous lower bounds down.

| Flavours and mass | LL only | RR only | RR = LL | RR = −LL | Real LL only, imaginary LL:RR = 3:−5 | Allowed maximum |
|---|---:|---:|---:|---:|---:|---:|
| 3, $\Delta=1/16$ | 135 | 135 | 135 | 134 | inconclusive | 15 |
| 3, $\Delta=1/4$ | 297 | 296 | 297 | 293 | inconclusive | 15 |
| 3, $m=2$ | 585 | 584 | 584 | 577 | 202 | 15 |
| 4, $\Delta=1/16$ | 2239 | 2238 | 2238 | 2234 | 2184 | 28 |

Thus at $\Delta=1/16$ the sparse three-flavour couplings cannot give eight
crossings at four flavours, **even after retuning both independent
scales**. At each listed mass a single complex swap, or exactly equal
or opposite complex swaps, fails with zero fields. Other masses, data
fields, imaginary ratios, and clocks have additional freedom.

For each of the three nonzero-field schedules in
[the input](../finite_inputs.json), keep its real field and real swap
ratios together in $X$ and its imaginary swap ratio in $Y$. Apply exactly
the same two-independent-scale test at four flavours, with the new
four-flavour clock but the original physical $\Delta$. The lower bounds
on $|\Re a_6|$ are 3881 for the tied point at $4/27$, 5670 for the smaller
integers at $6/31$, and 9033 for the balanced point at $1/4$. All exceed
28. The independent word-based derivation of the sparse four-flavour case
is in the [audit](../audit/obstruction_n4.json).

The clock coefficients are exact. For three flavours the endpoint weight
is $(5-\sqrt5)/20$ and the two middle weights are each $1/2-w$.
For four flavours the five weights are $(1,3,4,3,1)/12$.
The Green function of the nonnegative nearest-neighbour grid satisfies
$R(m)=(2mI-A)^{-1}\ge0$ entrywise and $R'=-2R^2$. Each entry of $-T$
is a sum of products of three nonnegative Green-function entries. It
decreases as $m=2\cos(\pi/(n+2))+\Delta$ increases. Exact rational
contractions at two dyadic mass endpoints therefore bracket the entire
hopping matrix. The subsequent cofactor, trace and minor operations round
outward on a 112-bit dyadic grid.

Run `python3 contrib/d7_simple_coefficients_20261129/constraints/trace_test.py`
from the repository root. It uses the standard library and the published
rational contraction. [Machine output](trace_bounds.json)
