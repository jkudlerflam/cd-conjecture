# Common-amplitude and finite-conversion bounds

Two different one-parameter intervals follow from the disjoint broad
root brackets of the [independent audit](../audit/roots.json).
Each interval preserves $2n$ simple roots and distinct unordered
momentum-pair products. Values in the last column are rigorous lower
bounds valid throughout either interval, considered separately.

| Seed | Relative halfwidth for the common weak scale at leading order | Sufficient $\lvert g\rvert$ for the exact-in-$g$ quadratic coefficient of $\lambda^2$ | Pair chord |
|---|---:|---:|---:|
| Tied, three flavours | $3.8\,10^{-5}$ | $0<\lvert g\rvert\le 2^{-19}$ | $>.015$ |
| Small integers, three flavours | $3.9\,10^{-5}$ | $0<\lvert g\rvert\le 2^{-18}$ | $>.017$ |
| Field free, three flavours | $6.3\,10^{-5}$ | $0<\lvert g\rvert\le 2^{-21}$ | $>.016$ |
| Single rail, two flavours | $3.6\,10^{-4}$ | $0<\lvert g\rvert\le 2^{-12}$ | $>.057$ |
| Balanced, three flavours | $1.1\,10^{-5}$ | $0<\lvert g\rvert\le 2^{-18}$ | $>.013$ |

### Varying the common weak scale

Fix $\Delta$ and replace every weak physical coefficient by
$(1+e)$ times its original value. At each endpoint $t=\tan(k/2)$ of
the audited root brackets, compute the coefficients of
$\det((1+t^2)h(k,e))=c_0+c_1e+c_2e^2+c_3e^3$ by exact interpolation
in the appropriate real quadratic field. For each displayed halfwidth
$r$, all twelve three-flavour endpoints obey
$|c_0|>r(|c_1|+r(|c_2|+r|c_3|))$. Thus the signs persist, and the
degree bound exhausts every root. The certified pair-product discs depend
only on the bracket positions. This perturbation changes the weak energy
scale relative to the fixed walks and mass. The independent-quadrature
and joint-mass halfwidths in the audit address different directions.

### A sufficient interval at fixed nonzero conversion

Let $S$ be the physical antisymmetric port from the whole two-cell W code
to two active heads, without its scalar factor $\lambda$. Its norm is
$\sqrt{2}\,w_0$, because a normalized two-cell clock has amplitude
$w_0$ at touching endpoints and the output BA−AB has norm $\sqrt{2}$.
Use the bare resolvent $R_0=A^{-1}$ and unit conversion $C$;
$A\succeq2\Delta I$ and $\|C\|\le2$.
The two-cell term at order $\lambda^2$ is $-S^t(A+gC)^{-1}S$.
Two symmetric resolvent identities give the [exact remainder](../RUNS.md).
In $\tau=\lambda^2g^2w_0^2$ units it is

$$
E=-g^2 Y_2^t (A+gC)^{-1}Y_2/w_0^2,\quad
Y_2=CR_0CR_0S .
$$

The source and $Y_2$ have BA/AB head parity; each $C$ switches to or
from AA/BB. With $D=R_0^{1/2}CR_0^{1/2}$ we have
$\|D\|\le1/\Delta$. Between equal-parity vectors only even powers
of $gD$ contribute to $(I+gD)^{-1}$. Also
$\|Y_2\|\le\sqrt2\,w_0/\Delta^2$. For $|g|<\Delta$ this gives

$$
-Q I\preceq E\preceq0,\qquad
Q=\frac{g^2}{\Delta^5(1-g^2/\Delta^2)} .
$$

If $c$ is the vacuum scalar of $E$, the one-particle coefficient
$h_E=E_1-cI$ has norm at most $Q$. The two endpoints of a cell bond
embed a Bloch vector as $x\mapsto(x,e^{ik}x)$. Therefore the quadratic
symbol changes by at most $2Q$ at any momentum. Removing its
Jordan–Wigner lift from $E$ leaves a full two-cell nonquadratic remainder
of norm at most $(2n+1)Q$, using $\|E-cI\|\le Q$.
At the displayed bounds the rationally evaluated endpoint eigenvalue
gaps all exceed $2Q$. The established signs persist; root simplicity
and pair separation again follow by exhausting the degree.

This bound controls the exact-in-$g$ **quadratic part of the coefficient
of $\lambda^2$**, on the prescribed cells. It also bounds a local
interaction. Extending these statements to the thermodynamic interacting
ground state at fixed nonzero $\lambda$ requires additional estimates.

Run `python3 contrib/d7_simple_coefficients_20261129/constraints/scale_box.py`.
It uses the independently reconstructed hopping and physical matrix and
checks all endpoints in exact arithmetic. [Machine output](scale_boxes.json)

### Simultaneous physical perturbations at the finite IAS points

The [a posteriori certificates](../audit/finite_certificates.json) establish
much larger conversion values at particular points. The tied seed has six
simple roots at $g_0=1/512$ and $1/2048$, with respective minimum pair
chords above .04168401 and .05160188. The variational identity for a
dyadic approximate solve leaves a negative residual Gram matrix; the
active gap bounds its norm. This gives strict endpoint gaps on wider
brackets. The code below uses those true lower bounds after subtracting
the solve uncertainty.

Consider a center with $g_0>0$ and $\tau_0=\lambda^2 g_0^2 w_0^2$. Keep
the walk and $\lambda$ scale fixed. In addition to independent changes
of $g$ and $\Delta$, perturb each *physical* weak coefficient by at most
$\rho\tau_0$ about its nominal value. Equivalently in the perturbation
expansion these intervals apply to the coefficients after dividing by
$\lambda^2$. The weak coefficients can vary independently of $g$.

Write $d=0.9\Delta_0$, $h=1.1g_0$, $a=d-h>0$, and initially restrict all
mass and conversion movements to 10% of their center. In instantaneous
$\tau$ units the active two-cell contribution is
$F=-Y^tR_gY$ with $Y=CR_0S/w_0$. We have $\|Y\|\le\sqrt2/d$,
$\|\partial_\Delta Y\|\le\sqrt2/d^2$, $\|R_g\|\le1/(2a)$.
Differentiate the quadratic form. Vacuum scalar subtraction and the
two-endpoint Bloch embedding cost a combined factor at most four. Bounds
on the mass and conversion derivatives of the carrier symbol are

$$
A=4\left[\frac{2}{d^3a}+\frac{1}{d^2a^2}\right],\qquad
G=4\min\left\{\frac{1}{d^2a^2},
\frac{2h}{d^5(1-h^2/d^2)^2}\right\}.
$$

The second conversion estimate differentiates the equal-parity
resolvent $R_0^{1/2}(I-g^2D^2)^{-1}R_0^{1/2}$. Normalizing the
*physical* weak inputs at the changed $g$ multiplies their nominal values
and perturbations by $r=g_0^2/g^2$. Here $r<2$ and
$|r-1|\le3|\delta g|/g_0$. Let $B$ bound the nominal projected weak
matrix norm in $\tau_0$ units by its largest field magnitude plus twice
the largest sum of absolute swap quadratures. Each changed field or
swap enters with nonnegative clock weights of sum at most one per
diagonal or per edge. This bounds the combined weak perturbation by
$8\rho+3B|\delta g|/g_0$. The full symbol changes by at most
$A|\delta\Delta|+(G+3B/g_0)|\delta g|+8\rho$.

| Finite point | $\lvert \delta\Delta\rvert$ | $\lvert \delta g\rvert$ | Each physical weak halfwidth / $\tau_0$ | Pair chord |
|---|---:|---:|---:|---:|
| Tied, $g_0=1/512$ | $7.0\,10^{-13}$ | $1.4\,10^{-11}$ | $3.4\,10^{-9}$ | $>.014$ |
| Field free, $g_0=1/2048$ | $1.2\,10^{-13}$ | $7.0\,10^{-12}$ | $1.9\,10^{-8}$ | $>.0095$ |
| Small integers, $g_0=1/128$ | $5.0\,10^{-12}$ | $1.1\,10^{-10}$ | $8.7\,10^{-9}$ | $>.018$ |
| Balanced, $g_0=1/128$ | $3.0\,10^{-12}$ | $6.6\,10^{-11}$ | $1.9\,10^{-9}$ | $>.0072$ |
| Single rail, $g_0=1/32$ | $7.6\,10^{-9}$ | $6.5\,10^{-8}$ | $3.1\,10^{-7}$ | $>.076$ |

These are sufficient simultaneous radii. Degree saturation keeps all
roots simple and the wider interval discs give the displayed pair
margins. The supported changes include restoring missing quadratures
and breaking ties. They apply to the vacuum-normal-ordered quadratic
part of the coefficient of $\lambda^2$, exact in $g$.
Run `python3 contrib/d7_simple_coefficients_20261129/constraints/finite_box.py`.
[Bounds for all thirteen saturated points](finite_boxes.json)
