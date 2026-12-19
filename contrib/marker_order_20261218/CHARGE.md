# A material plateau and an extensive price for changing the count

## Result

**[Proved]** Use the six-state nearest-neighbour chain and
parameters of [the fixed-coupling theorem](RINGS.md). Write
$M=\sum_j M_j$ with $M_j=1_{\{W,A,B,X\}}$, $b=n+3$,
$\tau=h^2t^{20}$. For every sufficiently large compatible
$L$ and all sufficiently small $t>0$, with these two thresholds
independent, the unrestricted ground space has **exactly**
$$
                   M_0=3L/b .
$$
For the ground energies at any other total material count $m$,
$$
             E_L(m)-E_L\ \ge\ \tau(c+g_0|m-M_0|),               \tag{1}
$$
where $c,g_0>0$ depend only on the fixed controls.
Thus a field $\tau g M$ with $|g|\le g_0$ leaves the whole
ground space unchanged. The thermodynamic energy density in
this interval is exactly $e(0)+3\tau g/b$. Here $g$ couples to
**all** material letters. In the original model $g=0$.

Long-range marker order alone would allow a delocalized added
particle. The argument below tests the cumulative count on bonds
and retains its integer values.

## Heights on the covering line

For each classical material configuration, lift to $\mathbb Z$
and choose heights on bonds, indexed by their left site, with
$$
 H(j)-H(j-1)=b M_j-3,\quad H(0)=0,\quad
 H(j+L)-H(j)=b m-3L .
$$
For each translate $w^p$ of $1110^n$, use the periodic height
$h_p$ with increments $b w^p_j-3$ and $h_p(0)=0$.
For an interval $I$ of $R$ consecutive bonds set
$$
    d_I^{\rm ht}=\min_{p,z\in\mathbb Z}
       R^{-1}\#\{j\in I:H(j)\ne h_p(j)+z\}.                      \tag{2}
$$
Take $p$ modulo $b$. This is a diagonal observable local to
the interval because any common shift is immaterial. The
minimum is attained by a template matching at least one site.
Two distinct templates differ on at least one bond per period,
since equality would imply agreement of all increments and
then equality of the shifts. Hence their relative separation
is at least $1/(2b)$ on intervals of length at least $2b$.

The [multiscale criterion](README.md) applies to (2), as can
be seen directly from its two steps.

* If the material indicators on the $R_0-1$ interior sites
  match one translate, then $d_I^{\rm ht}=0$. Support on
  $d_I^{\rm ht}\ge\delta$ therefore costs $c_1\tau$ by
  [excision](EXCISION.md) and the upper and lower surface
  bounds of [the ring proof](RINGS.md). Use an even $R_0$
  sufficiently large, then take $t$ small and $L$ large.
  The cost constant can be chosen before $R_0$.
* The only physical terms changing heights are the bounded
  carrier walks through data. A single walk changes the height
  by $\pm b$ at **one** bond, up to a common shift on the
  interval. In particular this holds across the choice of
  origin. Each distance on a subinterval can change by at most
  the reciprocal of its length. The partitions at parent size
  $R$ therefore vary by at most $C j^2/(\delta R)$ per walk
  at step $j$, with zero variation for bonds outside the
  parent. For each walk the double commutator multiplies its
  matrix elements by minus half the sum of squared partition
  differences. Bound its expectation with the two diagonal
  endpoint probabilities, which require a carrier on the bond.
  The [physical carrier bound](CARRIERS.md) gives precisely
  the error $Cj^4(E+\tau)/(\delta^2 R)$ for total excess $E$.

On overlaps the heights use one common lift and hence the
same templates, with the integer shift included. The
three-interval propagation goes through verbatim and yields
a cost at least $c_1\tau/2$ for support on $d_I^{\rm ht}\ge
2\delta$ at every dyadic scale $R=2^jR_0$ up to $L$.
Applying the last sine and cosine partition of that proof
to an **arbitrary** normalized state gives
$$
 \frac{c_1\tau}{2}\Pr(d_I^{\rm ht}\ge3\delta)
       \le E+\frac{C_\delta}{R}(E+\tau).                         \tag{3}
$$
Only the second localized component's nonnegative excess
is needed.

## Winding forces an excitation

Take $L/8<R\le L/4$ dyadic and the bounded overlapping cover
of [the ring proof](RINGS.md). If every distance is less than
$3\delta$, the templates agree on successive overlaps by
separation, for $12\delta<1/(2b)$. Continue up to the translated
copy of the first interval at distance $L$. Since $b\mid L$,
its template is the first one shifted vertically by $b m-3L$.
Uniqueness on overlaps forces this shift to vanish. Thus in
any sector $m\ne M_0$ at least one bad event occurs with
certainty. Sum (3) over the bounded cover and absorb the
$O_\delta(\tau/L)$ term. This gives $E\ge c\tau$ in every
such sector. It also proves that a ground vector cannot have
a component in any of them, since $M$ is conserved.

## Two field values suffice for the linear bound

Choose $g_0>0$ small enough that the strict spacing inequalities
still hold at $\nu\pm g_0$. The preceding arguments work for
$H+\tau g M$ at $g=\pm g_0$. Indeed, the rotation preserves
$M$, since each creation, propagation and return preserves
total material, and $\widehat N_W=M$ for the
[neutral lift](LOCAL.md). Thus the only change in the rotated
expansion is the substitution $\nu\mapsto\nu+g$. In the local
carrier erasure the extra field costs at most $\tau|g|$ per
erased carrier, absorbed in the same inequality. All the
bond cuts, commutations and walk bounds still apply. Equivalently
one may work from the start with this additional conserved field.
No replacement of the bare W-only term by a material field is
assumed in the physical definition.

Take the worse constants for the two endpoints and zero.
The minimum at each endpoint is in sector $M_0$, hence
$E_L(m)+\tau gm\ge E_L+\tau g M_0+c\tau$ for $m\ne M_0$.
Use the sign of $g$ opposite to $m-M_0$ to obtain (1).
The thermodynamic assertion follows along compatible lengths.

## Provenance and limits

Codex (GPT-6), 2026-12-19. Analytic proof. The conserved quantum
number here counts material. Data spins in state 1 do not
contribute to it. This leaves all possible gapless neutral excitations
and their interacting infrared theory to be analyzed.
