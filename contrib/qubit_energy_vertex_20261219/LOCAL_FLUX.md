# Recovering both speeds at one geometry

**[Proved under the folded-current hypothesis.]**
In the [mixed flux test](FLUX.md), interchanging
the two probe signs at a *single* geometry eliminates
the reflected kernel from the direct flux matrix.
The other two metrics still contain images. But their
normalizations on the two signs multiply to quantities
independent of the unknown reflection signs. This gives
two speed determinations at one geometry, and a
necessary and sufficient test of the full two-current
matrix identities there. No regression across
positions is required.

All three measurements may have their stated separated
filters. Use exactly the same endpoint filters, and in
each tensor the same middle filter for the two sign
arrangements. Energy and flux can use different middle
filters. The [operator, boundary and error assumptions](FLUX.md#identifications-and-consequences)
still apply. A fit at one geometry allows new overlaps
and speeds there. Agreement across geometries is an
extra requirement.

## Removing the sign dependence

Write $C_\pm$ for the negatives of the same-sign
connected pairs and $H_\pm$ for the same-sign energy
vertices times $2\pi$. With the notation of
[the energy formula](README.md#strip-hypothesis-and-identity),
let $d,b$ be the pair kernels, $p,q$ the energy kernels
and $r,s$ the respective flux kernels called $p,q$ in
(5). Write $J_1,J_2$ for the left sides of (5), both
with positive-sign probe index first. Define
$$
 M=\frac{J_1+J_2}{2r},\qquad
 c_0=\sqrt{d^2-b^2},\qquad h_0=\sqrt{p^2-q^2},
 \qquad f_\pm=\frac{p\pm q}{d\pm b}.
$$
For the stated filters $r>|s|$, $d>|b|$ and $p>|q|$ by
the pointwise direct and image inequalities and averaging.
Assume the four real symmetric metrics are positive
definite. Put
$$
 D=c_0 C_+^{-1/2}M C_-^{-1/2},\qquad
 G=h_0 H_+^{-1/2}M H_-^{-1/2}.
$$
With two independent modes in both signs, the square
roots of the singular values of $D$ and the singular
values of $G$ must both be the two speeds. For any
number of modes both largest estimates are lower
bounds on the maximum speed in this model.

In fact, writing $F_\pm$ as in (5), $v_a>0$ and
$\sigma_a=\pm1$ for the speeds and reflection signs,
$$
 Q_\pm=C_\pm^{-1/2} F_\pm
              \operatorname{diag}\sqrt{d\pm\sigma_a b}
$$
have orthonormal rows. The flux average eliminates
$s$ exactly and
$\sqrt{d+\sigma_a b}\sqrt{d-\sigma_a b}=c_0$.
Therefore $D=Q_+\operatorname{diag}(v_a^2)Q_-^t$.
For $G$ use the analogous factors with
$\sqrt{v_a(p\pm\sigma_a q)}$, giving $v_a$ in the
middle. This proves both assertions by the operator
norm bound and orthogonality in the square case.
It also shows that the larger estimates cannot
under this reasoning bound the speed of **each** mode.

## Exact two-current criterion

Suppose $D$ invertible and $f_+\ne f_-$. Put
$$
 \begin{aligned}
 V&=(DD^t)^{1/4},\quad W=V^{-2}D,\\
 X&=C_+^{-1/2}H_+ C_+^{-1/2},\qquad
 Y=W C_-^{-1/2}H_- C_-^{-1/2}W^t,\\
 a&=(f_++f_-)/2,\quad k=(f_+-f_-)/2,\quad
 S=(X V^{-1}-aI)/k,\\
 D'&=c_0 C_+^{-1/2}\frac{J_1-J_2}{2r} C_-^{-1/2}.
 \end{aligned}
$$
Here $W$ is orthogonal. The two-current identities
for these six measured matrices hold for some
real overlaps, signs and positive speeds **if and
only if**
$$
        XY=f_+ f_- V^2,\qquad S=S^t,\quad S^2=I,\qquad
                         D'=(s/r)S D.                            \tag{6}
$$
This is a criterion on the indicated matrices, leaving
out the separately tested symmetry-forbidden entries.

Indeed in a fit $V,W,S$ are
$Q_+\operatorname{diag}(v_a)Q_+^t$, $Q_+Q_-^t$ and
$Q_+\operatorname{diag}(\sigma_a)Q_+^t$. The two
energy matrices become $V(aI\pm k S)$. Equations (6)
follow, as does $X+Y=2a V$. Conversely the symmetry
of $S$ implies $X V^{-1}=V^{-1}X$, hence $S,V$
commute. Diagonalize them together by $Q_+$, taking
the diagonal entries as signs and speeds. Set
$Q_-=W^t Q_+$ and recover $F_\pm$ from the displayed
definition of $Q_\pm$. This realizes both pairs.
The definition of $S$ gives the first energy and the
product identity the other, since
$(aI+k S)(aI-k S)=f_+ f_- I$. The polar definition
gives the average flux and the last identity its
difference. This works with repeated speeds too.

## Numerical diagnostics

Use the symmetric parts of $C_\pm,H_\pm$ in measured
data, checking positivity. For $E=V^2-XY/(f_+f_-)$
report the following quantities with Frobenius norms
except where indicated.

* **Product** is $\|E\|/\|V^2\|$, **balanced** is
  $\|V^{-1} E V^{-1}\|_{\rm op}$.
* **Signs** is $\|S-S^t\|+\|S^2-I\|$.
* **Image** is $\|D'-(s/r)SD\|/\|D\|$.
* **Sum** is $\|(X+Y)/(2a)-V\|/\|V\|$.

Large balanced or sign errors can occur near singular
$D$. All columns are diagnostics on these tensors.
They do not supply lattice uncertainty bounds.

**[Numerical, even 128-site pilot.](FLUX.md#even-128-site-pilot)**
All 27 placements have positive symmetrized metrics.
Using the [measured arrays](flux_even128.csv), the
larger $D$ estimate spans 0.33157–0.34038 and the
larger $G$ estimate 0.33126–0.33954, close to the
energy fits. The smaller medians are 0.04961 and
0.05224 but their minima reach 0.00594 and 0.00079.
The product error spans 6.92%–11.15% with median
8.89%. Its balanced version has median 0.491 and
maximum 61.3. Resolving one fast direction this way
does not validate an exact two-mode model.

Codex GPT-6, 2026-12-19. No independent review.
Run `python3 local_flux.py flux_even128.csv`
here with NumPy and SciPy in under one second.
The [script](local_flux.py) tests both signs of
the flux convention with the [direct Wick
calculation](test_flux_fit.py) at 128 and 256,
then tests 96 generated mixtures including repeated
speeds and extra currents. [Output](local_even128.txt).
Each placement label gives the middle, left and
right filter indices in that order.

## Even 256 sites

**[Numerical.]** Run `python3 local_flux.py flux_even256.csv`
on the [even data](FLUX.md#even-256-sites) to get this
[output](local_even256.txt). All 27 geometries have
positive symmetrized metrics.

| Estimate or defect | Minimum | Median | Maximum |
|---|---:|---:|---:|
| $D$ slow | .04143 | .06679 | .07008 |
| $D$ fast | .30952 | .31328 | .32091 |
| $G$ slow | .03046 | .07575 | .09165 |
| $G$ fast | .30610 | .31754 | .32116 |
| Product | .02567 | .03890 | .05576 |
| Balanced product | .09195 | .29091 | .86720 |
| Signs | .47929 | 1.43449 | 2.64210 |
| Image | .01071 | .02912 | .06201 |
| Sum | .01719 | .04417 | .06220 |

All product errors here are smaller than the smallest
one at 128. The smallest balanced product error still
exceeds 9%, and the slow estimates vary substantially.
Length dependence in two checkpoints does not establish
convergence. In particular the algebraic two-current
criterion fails on each finite tensor.

## Odd 256 sites

**[Numerical.]** Run `python3 local_flux.py flux_odd256.csv`
on the [odd data](FLUX.md#odd-256-sites). The
[output](local_odd256.txt) again has positive symmetrized
metrics at every placement.

| Estimate or defect | Minimum | Median | Maximum |
|---|---:|---:|---:|
| $D$ slow | .04884 | .07109 | .07558 |
| $D$ fast | .30794 | .31188 | .31991 |
| $G$ slow | .03997 | .08376 | .09592 |
| $G$ fast | .30370 | .31605 | .32001 |
| Product | .02366 | .03946 | .05660 |
| Balanced product | .11439 | .30133 | .50867 |
| Signs | .63491 | 1.60971 | 2.76495 |
| Image | .00968 | .03118 | .06256 |
| Sum | .01683 | .04524 | .06332 |

The median product error is 3.95% versus 3.89% in
even parity, with balanced medians 30.1% and 29.1%.
The algebraic criterion fails throughout both runs.
