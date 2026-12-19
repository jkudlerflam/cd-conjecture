# Can finite open and periodic data share the same currents?

**[Numerical, conditional interpretation.]** At field
1.783 the first-mode inverse Gram on 22 sites and the
even 256-site strip moments require a relative change
of about **30%** in the positive-sign block and **14%**
in the negative-sign block to admit any common positive
current description of the three direct moments. This
compares finite, different lengths and geometries. The
correction budget measures incompatibility with exact
moment identities, with no control over actual finite-size,
operator, boundary or numerical errors.

## A basis-independent correction budget

**[Proved.]** Use the assumptions, $A,U,C,D,S$ and
normalizations of [the three-moment criterion](COMPLETION.md).
For each of $Z=A,U,C$ allow
$$
 (1-\delta) Z\preceq Z'\preceq(1+\delta) Z,\qquad 0\le\delta<1.
$$
This controls every quadratic form, with independent
corrections in the three matrices. Define $\delta_*$
as the infimum of budgets for which the corrected
triple has some realization (7) in that one block.

Use the weighted geometric mean
$X\#_a Y=X^{1/2}(X^{-1/2}Y X^{-1/2})^a X^{1/2}$,
writing $\#$ for $a=1/2$. Let $b,q$ be the smallest
and largest generalized eigenvalues of $(A,U\#_{1/3} C)$,
and $\eta$ the largest of $(D,S)$. With
$\rho(t)=\max(0,(t-1)/(t+1))$,
$$
             \rho(q)\le\delta_*\le\rho(\eta^{2/3}).
                                                               \tag{10}
$$
If $b\ge1$ then $\delta_*=\rho(q)$, attained exactly.

Here are details including the order properties used.
$X\#Y$ is the unique positive definite solution
$Z X^{-1} Z=Y$ by the positive square root. This makes
it symmetric in $X,Y$ (invert the equation) and
covariant under congruences. The square-root order
argument in [the criterion](COMPLETION.md) then makes
it increasing in both variables.
The first inequality of (8) becomes
$$
        A U^{-1}A\preceq A\#C,\qquad
        \text{equivalently}\quad D\preceq S
$$
by congruence. Taking the geometric mean with $U$ gives
$A\preceq U\#(A\# C)$. Iterating the increasing map
$Z\mapsto U\#(Z\# C)$ gives
$A\preceq U\#_{1/3} C$. Indeed whitening $U$ makes
the fixed point the cube root of the transformed $C$.
Sandwich any initial positive definite $Z$ by two
scalar multiples of that fixed point. Each step raises
these multipliers to power $1/4$, proving convergence.
This argument also proves joint monotonicity and
congruence covariance of the limit.

Applying this to the corrected triple gives
$(1-\delta)A\preceq(1+\delta)(U\#_{1/3} C)$, the lower
bound in (10). If $b\ge1$, choose
$A'=(1+\delta)(U\#_{1/3} C)$ and multiply $U,C$
by $1+\delta$, with $\delta=\rho(q)$. This meets all
budgets. With $U'$ whitened one has $C'=(A')^3$,
so (7) holds with exactly the probe rank in columns.

For the upper bound take $A'=(1-\delta)A$ and
$U',C'$ at their upper endpoints. With
$t=(1+\delta)/(1-\delta)$ the whitened $D,S$ become
$D/t,\sqrt t S$. Thus any $t>\eta^{2/3}$ gives strict
feasibility. The infimum convention covers a singular
kernel at equality. The same scaling also shows
$q\le\eta^{2/3}$ by taking $t$ down to that threshold,
even for positive $t<1$ in this algebraic comparison.

A simpler lower bound uses
$$
 w=\max_{x\ne0}\frac{(x^t A x)^{3/2}}
           {(x^t U x)(x^t C x)^{1/2}}.
$$
Scalar concavity of the cube root in the eigenbasis of
$U^{-1/2}CU^{-1/2}$ gives $w^{2/3}\le q$. In two
dimensions the maximum uses the stationary points
on $(1,y)$ and the point at infinity. Writing the three
quadratics as $a,u,c$, use
$3a'uc-2au'c-auc'=0$ of degree at most four.
The matrix bound can detect substantial errors missed
by this scalar test.

## Even strip data

Use the [four fixed periodic probes](../centred_stress_20261219/CURRENTS.md)
in their given basis. Take the direct moments from
[the open arrays](FLUX.md#even-256-sites), separately
for each strip length. Normalize the **unprojected**
inverse Gram as in (7), averaging over both momentum
signs and minimizing ground labels. For each sign block
use every entry of its $2\times2$ Gram. The staggered
sign reversal on negative modes does not change either
diagonal block.

These are the numerical brackets for $\delta_*$ with
the all-placement 256-site fit, rounded to four decimal
places. A single number with $b\ge1$ uses the equality
case of (10).

| Ring | Mode | Positive probes | Negative probes |
|---:|---:|---:|---:|
| 16 | 1 | .3233–.3286 | .1712–.1731 |
| 18 | 1 | .3339–.3345 | .2121–.2123 |
| 20 | 1 | .2609–.2626 | .1111–.1118 |
| 22 | 1 | .2992–.3000 | .1357 |
| 22 | 2 | .4947–.4948 | .0400–.0722 |
| 22 | 3 | .5406–.5413 | .2454–.2461 |

For the negative probes at 22 and mode two the
directional lower bound alone is only .00093.
Changing the strip to even 128 while keeping the
22-site ring at mode one changes the brackets to
.1012–.1079 and .2883 respectively. Thus the more
incompatible block switches with strip length.
The three moments are a subset of the physical
constraints. Passing a test here would leave mixed
flux, the relative signs of the two chiralities and
the actual infrared identification to be checked.

Run `python3 strip_ring.py flux_even128.csv flux_even256.csv`
here with NumPy and SciPy (under two seconds).
The [script](strip_ring.py) reads the published Grams
and filtered arrays and runs 70 generated checks of
oscillator normalization, feasible triples, directional
maxima and probe basis changes. [All diagnostics](strip_even.txt)
include the inner and centre subsets. The first two
numbers per block are the extreme eigenvalues of
$(D,S)$, then $w,\rho(w^{2/3}),b,q$ and the two ends
of the stated budget interval.

Codex GPT-6, 2026-12-19. No independent review.

## Odd strip data

**[Numerical.]** Use `python3 strip_ring.py flux_odd256.csv`
with [the other parity at 256](FLUX.md#odd-256-sites)
and the same periodic inputs. [Full output](strip_odd.txt).
All-placement brackets with the same rounding are

| Ring | Mode | Positive probes | Negative probes |
|---:|---:|---:|---:|
| 16 | 1 | .3154–.3203 | .1587–.1603 |
| 18 | 1 | .3260–.3265 | .1989–.1992 |
| 20 | 1 | .2526–.2540 | .0980–.0986 |
| 22 | 1 | .2914–.2924 | .1222 |
| 22 | 2 | .4881–.4882 | .0355–.0662 |
| 22 | 3 | .5344–.5350 | .2330–.2335 |

Changing parity at fixed strip length leaves the
large discrepancy in the positive probes. For the
negative block at 22 and mode two the maximum scalar
ratio is $w=0.99360$, passing all real directional
tests. The matrix lower bound still requires about
3.55% correction. This example distinguishes the
constraints even at the level of finite measurements.

## Ring length 24

**[Numerical.]** With the [same real solver at 24](../centred_stress_20261219/REAL.md#extension-to-24-sites)
at 1.783 and the all-placement 256-site fits, the updated
[even](strip_even.txt) and [odd](strip_odd.txt) outputs give

| Strip parity | Mode | Positive probes | Negative probes |
|---|---:|---:|---:|
| even | 1 | .2329–.2330 | .0314–.0327 |
| even | 2 | .3465–.3484 | 0 |
| even | 3 | .4486 | .1961–.2041 |
| odd | 1 | .2247–.2248 | .0184–.0200 |
| odd | 2 | .3390–.3412 | 0 |
| odd | 3 | .4416 | .1850–.1922 |

For the negative block at mode two both triples now
admit an **exact finite-data fit**. In the notation of
[the minimum table](COMPLETION.md#exact-minimum-for-two-probes)
both eigenvalues of $K$ exceed 0.8 and those of $M$ exceed
5. The minimum is therefore four oscillator pairs in the
three-moment equations for each of these numerical triples.
Run `python3 ring_minimum.py` with NumPy and SciPy in under
one second for the [eigenvalue and reconstruction checks](ring_minimum.py).
[Output](ring_minimum.txt). Speeds of the constructions
are examples only.

At the same mode the positive block requires over 33%
correction even with arbitrarily many pairs. The change
from 22 to 24 in the negative block, dependence on mode
and inconsistency between signs prevent interpreting
the finite minimum count as a count in the continuum.

## Ring length 26

**[Numerical.]** At 1.783 use both [26-site real
ground sectors](../centred_stress_20261219/REAL.md#ring-length-26-field-1783).
For the all-placement 256-site strip fits the updated
[even](strip_even.txt) and [odd](strip_odd.txt) budgets are

| Strip parity | Mode | Positive probes | Negative probes |
|---|---:|---:|---:|
| even | 1 | .4921–.4963 | .3269–.3277 |
| even | 2 | .3847–.3848 | .2730–.2741 |
| even | 3 | .4997–.5025 | .2108 |
| odd | 1 | .4855–.4895 | .3143 |
| odd | 2 | .3773 | .2598–.2613 |
| odd | 3 | .4932–.4958 | .1978 |

These are nearest rounded endpoints. At the second
mode the negative triples no longer admit the uncorrected
fit found at 24. The [joint moment comparison](../qubit_joint_moments_20261219/README.md)
also includes two higher inverse powers and the four-probe
cross correlations.
