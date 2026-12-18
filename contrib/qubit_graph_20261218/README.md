# The full leading hopping graph and its compulsory displacement terms

## Statement and scope

**[Proved]** Take the one-site uniform Hermitian nearest-neighbour
qubit parent with unnormalized bond the outer product of
$(q(r)r^2,-r,r,1)$ with itself. Fix
$q=q(0)=\tan^2(\pi k/m)$, $0<k<m/2$, $\gcd(k,m)=1$,
$m\ge3$, and any real analytic $q(r)=q+\alpha r+O(r^2)$.
Put $a=\lceil\log_2m\rceil$, $D=2^a$, $p=a+1$.
At **fixed length**, take any open interval or a periodic ring
of length $L>2D+2$. Let $P$ allow every occupation word whose
pair distances through $D$ are absent except for $m$.

After the lower orders the surviving space is $P$. The complete
reduced coefficient at order $r^{2p}$ on this space is
$$
 \langle x,Kx\rangle=t_m
 \sum_{T\text{ allowed},\ (i,j)\subset T,\ j-i=m}
 |x_{T\setminus j}-x_{T\setminus i}+\eta_m\alpha x_T|^2
       +\langle x,Vx\rangle,\qquad
 \eta_m=\frac{m}{2q(1+q)}.                                      \tag{1}
$$
Here the sum uses present oriented edges, $t_m>0$ depends only on the
angle, and $V$ is **diagonal, nonnegative and independent of
$\alpha$**. It vanishes on words confined to a single residue
on open or compatible periodic chains. An exact finite recursion
below specifies every entry of $V$ and $t_m$.

In particular at $\alpha=0$ the only off-diagonal entries
are the allowed $m$-step hops with coefficient $-t_m$,
independent of spectators. At zero slope the sum in (1) is
the graph Laplacian with only admissible moves. On a single
residue (1) gives exactly a coarse rank-one parent with
forbidden vector $(0,-1,1,\eta_m\alpha)$. Displacing
$q$ supplies both a density interaction and a number-changing
companion, with $c_m=t_m\eta_m$, $\kappa_m=t_m\eta_m^2$.
This proves and extends the
[short-interval and finite-ring identities](../qubit_resonance_hierarchy_20261116/HIGHER_ORDER.md).
The statement is about an effective coefficient. It gives
no positive-velocity conformal limit at fixed microscopic coupling.

## Scaled rows

Use the [distance identities and lift](../qubit_dyadic_20261218/README.md)
at the running $q(r)$, writing
$A_d=\cos(d\theta)$, $B_d=\sin(d\theta)/\sqrt{q(r)}$,
$\theta=\arctan\sqrt{q(r)}$, $c_d=A_d/B_d$.
Orient edges in increasing order on the line or along the
short forward arc on the ring. Write $x_T$ for the amplitude
of $T$, and for $e=(i,j)$ of positive length $d\le D$, define
$$
 C_e(T)=B_d[x_T+r^2q(r)x_{T\setminus e}]
          +rA_d[x_{T\setminus j}-x_{T\setminus i}].
$$
Set $R_e=C_e/B_d$ except at $d=m$.
Minimize the leading cost over analytic lifts $x=x^0+O(r)$
of $x^0\in P$ with physical nearest rows $O(r^p)$.
This gives the reduced form by the finite spectral argument
in the linked proof. That proof of the lower spaces still
works with the displacement. The short divisors stay regular
and $C_m=O(r)$ on bounded vectors.

For $h=0,\ldots,a$ and fixed $T$, use all edges
$E_h(T)$ in $T$ of lengths $\le 2^h$, and define
$$
 b^h_e(T)=\lim_{r\to0} r^{h-p} R_e(T).
$$
At $d=m$ (only $h=a$), replace $R_e$ by $C_e/A_m(0)$.
The limits exist by the distance bound. Edges of length
$\le 2^{h-1}$ are **pinned** at zero, since their previous
scaled limit already exists. The initial cost is
$\sum_{T,e\in E_0(T)}|b^0_e(T)|^2$.

## Eliminate one scale by a weighted variance

For $h<a$, the differences of the $b^h_e(T)$ are fixed
by the next scale.

* For disjoint edges the difference vanishes. Substituting
  the two deletion rules in opposite orders cancels their
  common contribution. All remaining smaller-set residuals
  carry an additional factor $r$ or $r^2$.
* For edges sharing a site $j$, use the three-site identity
  (1) of the [distance proof](../qubit_dyadic_20261218/README.md).
  If their other endpoints are within $2^h$ the difference
  again vanishes by the scaled bound. Otherwise $j$ is between
  the other endpoints $i,l$ on the short arc. Write
  $u=j-i$, $v=l-j$ there. Then
  $$
    |b^h_{ij}(T)-b^h_{jl}(T)|^2
       = F_{uv}^2 |b^{h+1}_{il}(T\setminus j)|^2,\qquad
    F_{uv}=\begin{cases}
      c_u+c_v & u+v\ne m,\\
      c_uc_v-q & u+v=m .
    \end{cases}                                                \tag{2}
  $$
  All factors on the right use $q(0)$. The second case
  uses $A_m(0)/(B_u(0)B_v(0))$. Reversing the order of
  the two short rows has no effect on the cost.

If no edge is pinned the common additive constant in the rows
is free. If one is pinned the differences determine all the
rows. To see that there is no further compatibility condition,
modify the shortest-pair lift as follows. For each forbidden
set choose one shortest nonresonant edge of length $d_*$.
Prescribe its residual to be **any**
$r^{p-\lceil\log_2 d_*\rceil} t_T$, in place of zero.
Use $x_T=x^0_T$ on allowed sets. The same induction proves
all the bounds. The chosen residual is small enough at every
tested length, and equations (2) determine the other leading
rows once the higher ones and this chosen value are fixed.
Each free group has its own such $t_T$ at exactly one scale.
Thus they may be minimized independently from the lowest
scale upwards.

Start with weights $w^0_e(T)=1$. Given weights $w_e=w^h_e(T)$,
replace $\sum_e w_e|b_e|^2$ after minimization by
$\sum_{e<f} M_{ef}|b_e-b_f|^2$ as follows.

* With no pins take $M_{ef}=w_e w_f/\sum_g w_g$, using zero
  when the denominator is zero. This is weighted variance.
* With pin set $Z$ take
  $M_{ef}=(1_{e\in Z}w_f+1_{f\in Z}w_e)/|Z|$.
  This averages the same cost relative to each pinned zero.

Using (2) adds $M_{ef} F_{uv}^2$ to
$w^{h+1}_{il}(T\setminus j)$, initially zero. All other
differences vanish. This proves the diagonal row recursion
without requiring a choice of independent paths or a
cluster approximation.

## The last scale, including all occupations

At $h=a$ write $y_T=x'_T(0)$ on a forbidden set. On every
nonresonant edge the row is
$$
   b^a_{ij}(T)=y_T+c_d[x^0_{T\setminus j}-x^0_{T\setminus i}].
$$
Minimize the weighted sum of its squares over $y_T$ with
all pinned rows required to vanish. This is a scalar minimum,
well defined by the lift. At a resonant edge the row is
$$
   b^a_{ij}(T)=x^0_{T\setminus j}-x^0_{T\setminus i}
                         +\alpha\eta_m x^0_T ,
$$
since $\partial_q B_m/A_m=m/[2q(1+q)]$ at the root.
It is independent of $y_T$.

If $T$ is forbidden, it has a nonempty collection of bad
(nonresonant) edges. A nonzero $x^0_{T\setminus j}$ requires
$j$ to belong to **every** bad edge. With at least two bad
edges there is at most one such site. The entire minimized
cost is then diagonal and nonnegative. With just one bad
edge its own row can be made zero, even when pinned. Each
resonant row can involve only one of the two deletions that
remove that bad edge. Again this is diagonal and nonnegative.
These costs together define $V$ and are independent of the slope.

For allowed $T$ only resonant edges enter, each with the
same weight $t_m=w^a_{0m}(\{0,m\})$ computed on the open
interval $[0,m]$. Indeed when computing the weight backwards,
the only operation is insertion strictly inside a contributing
edge. All external sites are more than $D/2$ away from that
interval and from each other, since $T$ is allowed and
$m>D/2$. They never enter any earlier edge list. No site can
lie strictly between endpoints at distance $m$. The length
hypothesis excludes a competing short arc. Thus every such
weight is the isolated one. It is positive by the necessary
resonant row estimate from the distance proof on $[0,m]$:
at zero slope a vector with unequal single amplitudes at the
ends has a strict scaled energy cost. For these one-particle
trials there is no forbidden-set contribution to $V$, as a
two-site set with one bad edge has no resonant row.
This proves (1).

Finally consider $\alpha=0$ and a uniform fixed-number state
on one residue. On an open interval or compatible ring it
is a limiting exact ground vector by the
[product pole construction](../qubit_resonance_hierarchy_20261116/PARENT_THEOREMS.md).
On intervals the same argument uses the actual number of sites
in each residue, whose sum is $L$. Thus each of the nonnegative
diagonal costs on its support vanishes. Since $V$ is slope
independent, the single-residue assertion follows for all slopes.

## Reproduction and provenance

Codex (GPT-6), 2026-12-18. Analytic argument using the earlier
project's exact parent, local coefficients and the distance
proof. No independent review is claimed.

Run `python3 weights.py` with SymPy from this folder (about a second).
It implements the backward recursion for $t_m$ on the endpoint
interval. Exact outputs for $k=1$, $m=3,4,5,6$ are
$128/3,1,20992-28160\sqrt5/3,832/2187$, respectively. The
last two values give $\kappa_m=80/3,52/3$. The printed table
through $m=16$ is floating point.

The [diagonal formula](POTENTIAL.md) reduces $V$ to a sum of
explicit nonnegative costs over consecutive particle spacings.
It includes full-spin matrix checks.
