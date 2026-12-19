# Finite-size levels, twists and the centred trace

## Physical statement

**[Proved, joint limit]** Use either three-site Hamiltonian of
[the thermal result](THERMAL.md), with the same definiteness
hypothesis and fixed even $n$. Set $L=bJ$, $\Delta=t^4g^4$,
$\xi=t(1+|\log t|)^p$, with $p$ large enough for the
[full operator comparison](COMPARISON.md). Let $E=E(t,g)$
be the actual thermodynamic ground energy per $b$ physical sites.
Use $X=X_g$ at fixed small $g>0$ and $X=X_0$ for $g\to0$.
Write $e_X$ for its thermodynamic ground energy per cell. Require
$J\to\infty$, $t\downarrow0$, $J$ above the polynomial logarithmic
threshold of that comparison and
$$
 J^2\left(\xi/g^4+\mathbf 1_{\{g\ \mathrm{moving}\}}g^2\right)
 \to0.                                                         \tag{1}
$$
For instance $t=J^{-12}$ works for $g=t^{1/5}$.

The **entire** physical ring spectrum of $(J/\Delta)(H-JE)$
in every bounded low-energy window agrees in ordered levels with
$b$ copies of $J(X-J e_X)$ up to $o(1)$. More precisely, at each
index where either ordered list is below a fixed cutoff, the
two entries are $o(1)$ apart uniformly. For any fixed $a>0$,
$$
 \frac1b\operatorname{Tr}e^{-a(J/\Delta)(H-JE)}
              -\operatorname{Tr}e^{-aJ(X-J e_X)}\to0.            \tag{2}
$$
This includes physical states outside all chosen marker layouts.
These are varying-coupling results. No asymptotic fixed-coupling
interacting conformal spectrum is inferred.

### Comparison proof

In [the cut bound](COMPARISON.md) fill the uncovered sites by
free cells as in [the thermal trace argument](THERMAL.md).
Every comparison block with $m>0$ uncovered sites has minimum
at least $J a_g+\Delta\min X_g+c t^4 m-C t^4\xi L$, since
joining to the filled ring costs at most $C\Delta m$.
The $m=0$ part has $b$ copies. Its compression upper bound has
the same error even on their sum. At the scale $J/\Delta$
the errors from the comparison, using $E=a_g+\Delta e_X+
O(t^4\xi+\Delta\mathbf 1_{\rm moving}g^2)$ and replacing
$X_g$ by $X$ if necessary, vanish by (1). The scaled defect cost
is at least $c J/g^4$. Min–max gives the ordered claim since
the scaled free minimum stays bounded, as shown below.

The compression also gives a trace lower bound with all $b$
copies by min–max. For the upper bound the extra relative
factor from $m>0$ is at most
$[(1+C e^{-acJ/g^4})^L-1]/b=o(1)$, by the same counting as for
the thermal trace. Together with the bounded spin traces below
this proves (2).

## Exact spin projection

Use the [right-to-left cell strings](../two_rail_turn_20261219/README.md#leading-spectrum).
For spin parity $\Pi$ the seam sign is $-\Pi$, since the product
$i\gamma_{J,i}\gamma_{1,j}$ of the two global alpha Majoranas
equals the physical closing term times $-\Pi$. Take the grids
$k=2\pi(l+\nu)/J$, $\nu=0,1/2$, with required parities
$\Pi_0=-1,\Pi_{1/2}=+1$. Use the excitation symbol
$$
 h(k)=2i\,\operatorname{diag}
       (e^{ik}T-e^{-ik}T^T,J_0)
$$
of [THERMAL](THERMAL.md), at the selected reference value.
The unrestricted vacuum energy equals half the sum of the
negative eigenvalues over the grid. An excitation toggles
parity and costs one positive eigenvalue, using half the
nullity for zero modes.

If there are no zero modes the unrestricted vacuum has parity
$$
 p_\nu=
 \prod_{0<k<\pi}(-1)^{\operatorname{rank}1_{h(k)<0}-n}
 \prod_{k\in\{0,\pi\}\ {\rm on\ grid}}
       (-1)^{n/2}\operatorname{sgn}\operatorname{Pf}(h(k)/i).     \tag{3}
$$
All products are on the indicated grid. To verify it compare to
the even vacuum of the onsite $i\sum_i\alpha_i\beta_i$ in each
cell. In a $k,-k$ pair the Fourier Majoranas at $k$ give $2n$
ordinary complex fermions, with $n$ occupied in the reference.
Changing their occupied rank changes parity by the displayed sign.
Each self-inverse momentum is a real skew form in alpha-then-beta
order. Relative to the reference the parity ratio is the sign
of its Pfaffian divided by that of the reference. Indeed the
orthogonal change to positive two-mode blocks multiplies the
product of the Majoranas by its determinant, also the multiplier
of the Pfaffian. The onsite reference Pfaffian has sign
$(-1)^{n(n-1)/2}=(-1)^{n/2}$. At an exact zero either parity
has the same unrestricted minimum and the signed excitation
trace vanishes.

**Even $J$ simplification.** Both nonsingular grids give
$p_\nu=(-1)^{nJ/4}$. The positive momenta pair as $k,\pi-k$
with equal negative ranks, since the alpha blocks are transposes.
Only $k=\pi/2$ can be left over, contributing $(-1)^{n/2}$
by definiteness and the beta path. It occurs on the periodic
grid for $4\mid J$ and on the other grid for $J=2\bmod 4$.
The two periodic self-inverse moments together contribute
$(-1)^{n/2}$ since the alpha skew block changes sign.
This proves the simplification, including for transfers with
a skew part.

## Offsets on every sequence

Count all $2n$ crossings $k_i$ with multiplicity and let
$u_i>0$ be the absolute slopes in cell units. Pass to any
subsequence where $\{\nu-J k_i/(2\pi)\}\to r_{\nu i}$ on
the circle and the signs (3) stabilize, assigning either sign
in a singular grid. Set $B_2(x)=x^2-x+1/6$ on $[0,1]$ and
$$
 C_\nu=\frac{\pi}{2}\sum_i u_i B_2(r_{\nu i}),\qquad
 D_{\nu,\pm}=\prod_i\prod_{m\in\mathbb Z}
        (1\pm e^{-2\pi a u_i|m+r_{\nu i}|})^{1/2}.
$$
Then the limit of the physical trace on the left of (2) is
$$
       \frac12\sum_{\nu=0,1/2} e^{-a C_\nu}
             (D_{\nu,+}+\Pi_\nu p_\nu D_{\nu,-}).                \tag{4}
$$
Each $C_\nu$ is the scaled unrestricted sea offset. To obtain
the projected minimum add zero if $\Pi_\nu p_\nu=1$, and
otherwise add $\min_i 2\pi u_i\operatorname{dist}(r_{\nu i},\mathbb Z)$.
Minimize the answers over $\nu$. The choice of $p_\nu$ drops
out for a limiting zero, including any arbitrary assignments.

For the proof let $f(k)=\operatorname{tr}\min(h(k),0)/2$ by
spectral calculus. Away from the roots it is real analytic by
the separated sign projections. At each crossing the derivative
jump is $-\sum_{i\text{ there}}u_i/2$. Indeed the zero cluster
has a definite restricted derivative, hence the entire analytic
cluster contributes on one side and none on the other. In
particular the regular second derivative has bounded variation
even at coincidences. Two integrations by parts give
$\widehat f(s)=\sum_i u_i e^{-isk_i}/(4\pi s^2)+O(|s|^{-3})$.
Summing over the grid as in [the complex calculation](../d8_scaling_20261218/CASIMIR.md)
gives $C_\nu$. Linear growth in distance from the roots implies
at most $C(1+R)$ one-body absolute energies below $R/J$,
uniformly in $J$. Thus the unrestricted positive and signed
excitation products have uniformly negligible high scaled
energy tails. The low factors follow by linearizing on the
grid. The square roots count each Majorana pair only once,
including an even-dimensional nullspace. This proves (4) by
the parity projection, as well as bounded traces and minima
on all sequences. A parity mismatch is repaired by the least
excitation, giving the stated minimum rule.

### The minimizing sequence

Let $U=\sum_i u_i$. The physical scaled ground energy has
liminf bounded below by $-\pi U/24$ by $B_2\ge-1/12$.
It attains this limit along $4\mid J$ with
$J k_i/(2\pi)\to0\bmod 1$ simultaneously. Such a sequence
exists by applying simultaneous pigeonhole recurrence to
$4(k_i/(2\pi))_i$ and taking arbitrarily large multiples in
case of an exact period. Choose $t$ as in (1). The antiperiodic
vacuum then has even parity and realizes the lower bound.
On this sequence the complete trace becomes
$$
 \begin{aligned}
 &\frac{e^{a\pi U/24}}2
   \sum_{\sigma=\pm1}
    \prod_i\prod_{m\ge0}(1+\sigma e^{-2\pi a u_i(m+1/2)})\\
 &\qquad +2^{n-1}e^{-a\pi U/12}
    \prod_i\prod_{m\ge1}(1+e^{-2\pi a u_i m}).
 \end{aligned}
$$
In particular the periodic contribution has $2^{n-1}$ from
the $n$ zero-cost complex occupations and the parity projection.
There is no separate projection for each distinct velocity.

## Verification

Run `python3 packet.py` in this directory with NumPy (about
one second). [The code](packet.py) builds literal spin products
and compares complete parity spectra in 30 sectors for $n=2,4$,
including odd $J$, skew and symmetric transfers and exact zeros.
The maximum discrepancy was $4.5\,10^{-14}$ or less. For
$T=I_2$ both projected traces at $a=0.17$ agree with the last
formula within $1.9\,10^{-6}$ at $J=1024$. This is a check of
the free calculation. The physical comparison uses the analytic
bounds above. Codex GPT-6, 2026-12-19. No independent review.
