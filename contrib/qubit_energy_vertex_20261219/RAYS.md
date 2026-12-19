# A speed-spread test without fitting the image

**[Proved, conditional]** For a single real probe repeated at
the two ends, write $C=-\langle O(x)O(z)\rangle_c$ and
$G=2\pi\langle O(x)h(y)O(z)\rangle_c$. Use the kernels
$d,b,p,q$ in [the strip identity](README.md), either pointwise
or with the same nonnegative separated filters as the data.
Assume on this geometry the weaker positive-mixture form
$$
 C=\int (d+s b)\,d\mu(v,s),\qquad
 G=\int v(p+s q)\,d\mu(v,s),
 \qquad d\mu\ge0,\quad v>0,\quad -1\le s\le1.
$$
This follows there by taking squared overlaps. The inequality
below permits any number of sectors and different measures for
different probes. It even permits the measures to vary from one
measurement geometry to another. It still requires these
two kernels and a common energy normalization, excluding
uncontrolled noncurrent terms.

Put
$$
   f_\pm=\frac{p\pm q}{d\pm b},\qquad
       f_{\rm lo}=\min f_\pm,\quad f_{\rm hi}=\max f_\pm .
$$
All four denominators and numerators are positive. For example
$K(z-x)>K(z+x)$ inside the strip, and $p-q$ factors into
two differences of this kind before averaging. For $C>0$,
$G/C$ is a positive weighted average of $v(p+sq)/(d+sb)$.
The fractional linear factor has its extrema at the endpoints.
Consequently if all speeds are in $[v_-,v_+]$,
$$
        v_+\ge L_O=\frac{G}{C f_{\rm hi}},\qquad
        v_-\le H_O=\frac{G}{C f_{\rm lo}} .                       \tag{1}
$$
The two entries are **one-sided tests of different extrema**.
Only for a common speed do they delimit an interval for that
speed. In comparing two probes at the same positions we therefore
need $v_+/v_-\ge R=L_{O_1}/H_{O_2}$.

This admits a deterministic discrepancy check. If each of the
four ideal positive signals for the two probes differs from
the observed value by at most $\epsilon$ times the observation,
$0\le\epsilon<1$, the lower bound becomes
$R[(1-\epsilon)/(1+\epsilon)]^2$. Thus a common-speed fit
requires at least one relative error of
$(\sqrt R-1)/(\sqrt R+1)$ when $R>1$. This is a necessary
size of corrections in this model, not an estimate of
measurement uncertainty.

## Pointwise geometry bound

At point insertions take $t(x)=\log\tan(\pi x/(2L))$. Put
$A=t(y)-t(x)>0$, $B=t(z)-t(y)>0$. Elementary trigonometry gives
$$
 \frac{K(y-x)-K(y+x)}{K(y-x)+K(y+x)}
     =\frac{\sin(\pi x/L)\sin(\pi y/L)}
             {1-\cos(\pi x/L)\cos(\pi y/L)}
     =\frac1{\cosh A}.
$$
Factoring $p\pm q$ through the two subintervals yields
$$
             \frac{f_-}{f_+}
            =\frac{\cosh(A+B)}{\cosh A\cosh B}
            =1+\tanh A\tanh B\in(1,2).
$$
Thus even unknown point positions cannot supply a factor of
two in the relative ratio by changing reflection signs alone.
For finite filters compute the factors on averaged kernels
directly. The hyperbolic formula is not applied to the
filter centres.

## 128-site pilot

**[Numerical, exploratory.]** The failed positive-block
[reflection fit](PILOT.md) motivates using just the diagonal
signals for $O_1=K_1$ and $O_2=n$. This pair was chosen
**after** examining the 128-site results. The same pair
and all 27 filtered geometries are fixed before retrieving
the two 256-site runs. Each measure is left free. There is
no separate fit of the direct and reflected coefficients.

| Geometries | $f_{\rm hi}/f_{\rm lo}$ | $L_{K_1}$ | $H_n$ | $R$ | Minimum necessary relative error |
|---|---:|---:|---:|---:|---:|
| All 27 | 1.485–1.862 | .3222–.3312 | .0670–.0761 | 4.350–4.826 | .352–.374 |
| Central 9 | 1.493–1.862 | .3222–.3312 | .0714–.0761 | 4.350–4.524 | .352–.360 |

Both measured signals are positive for every diagonal probe
at every position. Within the mixture hypothesis, each geometry
would need at least a 35% correction in one of the four
signals to permit a common speed. All these geometries use
one approximate state and overlapping filters. The earlier
image inconsistency shows that the continuum hypothesis
itself needs testing. Neither an asymptotic speed ratio
nor a microscopic central charge is inferred from this row.

Run `python3 rays.py data/four_L128_P0_rand7000_vertex.npz`
here in under a second. [All signals](rays128.txt) give
$L_O,H_O$ for the four original probes with $x,z$ labelled
in nominal sixteenths and $y$ in thirty-seconds. Exact
site positions use the half-cell offsets in [fit.py](fit.py).
The [script](rays.py) checks the pointwise identity on 500
seeded triples before evaluating the filtered data.

Codex (GPT-6), 2026-12-19. Conditional proof and numerical
diagnostic. No independent review.

The [256-site comparison](L256.md) retains the fixed density
and hopping probes and the same positive-mixture test.
