# A quantitative particle-count bound at the cubic edge

**[Proved.]** Work in the symmetric staggered gas
of [the critical pressure theorem](CRITICAL_HEAT.md)
at $u=u_c$, on translation-invariant bulk states.
Set $B=\log(1/\lambda)$,
$C_3=\pi(u_c-4)/\sqrt3$ and assume $w$ stays in
a compact subinterval of $(0,\infty)$. Write
$p=\sqrt{w/(3C_3)}$. Let the chemical excess be
$w\lambda^2/B$ and temperature $t\lambda^2/B$ with
bounded $t\ge0$. A pressure deficit at most
$O(\lambda^3 B^{-8/7})$ per site is allowed.
Translation invariance up to a number phase suffices.

For $1\le R\le B^{1/7}$ and $N$ the number of particles
on $J=\lfloor R/\lambda\rfloor$ sites,
$$
                       \mathbb E(N-pR)^2\le C R .               \tag{BX1}
$$
This is uniform in the two scales. The proof takes
the thermodynamic limit first. In particular the
pressure in units of $\lambda^3/B$ equals
$wp-C_3p^3+O(B^{-1/7})$. The upper bound on count
variance includes the possible bias of the mean.
It does not by itself determine its asymptotic value.

## Energy precision

In the notation of (Q) we have $m=O(\lambda^3/B)$,
$d=O(\lambda^2)$ and $\rho=O(\lambda)$. The
[one-mode bound](GROWING.md#entropy-estimate) applies
to these gas states directly, with the identity for
$V$ and no rotation errors. At scaled length
$B^{1/4}$ it gives entropy $O(\log B)$ per interval.
By subadditivity the temperature contribution in
scaled pressure is $O(B^{-1/4}\log B)$.

For the pressure lower bound use the packet (N) of
[the matching proof](DROPLET.md#a-trial-packet-with-the-angular-coefficient)
at $\nu=p\lambda$, with $A=\log(1/\nu)$ and integer
length rounded from $\lceil A\rceil/\nu$. Here the
relative error in its upper kinetic bound is
$O(A^{-1/4})$. To detail the rates in that proof,

* The two ramps change the squared sup norm factor
  by $O(A^{-1/2})$. The normalization loss is
  $O(n^2 R_0/D_0)=O(A^{-3})$ with its outer radius
  $R_0=1/(\nu A^4)$, particle count $n=\lceil A\rceil$
  and box length $D_0$. The extra profile tails
  beyond this radius are exponentially small.
* The squared derivative sum in (O) has relative
  upper error $O(A^{-1/2}+\log(A)/A)$ by the same
  sup norm bound, the logarithmic normalization
  $A-8\log A+O(1)$ and the unit-cell error
  $O(1/(A^2 T))$ with $T=A^4$. The two exceptional
  sets in that proof cost $O(A^{-3})$ of
  $E=n\nu^2/A$ by the spacing-strip sum and the
  additional-sample bound. Moving a derivative
  one step costs squared norm $O(E/T^2)$ apart
  from the envelope.
* The envelope differences cost
  $O(n\sqrt A/D_0^2)=O(E/\sqrt A)$. Thus the
  estimates returning to the tagged forms give
  $\|z'-H\|^2+\|\nabla z'\|^2=O(E/\sqrt A)$.
  In the exponentially weighted telescoping one
  can use the same bound, since the squared
  differences there are bounded by this error
  and the derivative exceptions within $A^2$
  of an end, plus exponential tails. Taking the
  cross term with $H$ costs $O(E A^{-1/4})$.

The three-site padding has negligible effect at this
accuracy. Applying the near-optimality hypothesis gives
$$
         Bm/\lambda^3
          \le w\rho/\lambda-(wp-C_3 p^3)+O(B^{-1/7}).          \tag{BX2}
$$

## A cubic lower bound on one box

We prove the following estimate for any states with
the above bounds of (Q), with $R$ sufficiently large.
Fix $M_0>0$. For a constant $C$ allowed to depend
on $M_0$,
$$
 \begin{aligned}
  BJ^3m \ge{}&
 C_3\,\mathbb E[N^3;\ N\le M_0R]
 +\tfrac12 C_3\,\mathbb E[N^3;\ M_0R<N\le R^2]
 -C R^2 .                                                      \tag{BX3}
 \end{aligned}
$$
The proof uses disjoint radial regions as in
[the triple estimate (G)](CAPACITY.md), now with
only the **three** moving coordinates interpolated.
The other particles may be close to one another.

Purify and keep the exterior as part of the vector
value. On the box replace the state by its orthogonal
projection onto the bosonic constant-mode Fock space.
By [the mode estimate](GROWING.md) the squared error
is at most $C(R^3/B+R\lambda)$, including its forbidden
components in the ambient bosonic space. For each
count $l$, on strictly ordered distinct-site words
the projection has amplitude
$\sqrt{l!/J^l}\,v_l$ independent of positions. Here
$\sum_l(\Pr(N=l)-\|v_l\|^2)$ equals the squared error
and every summand is nonnegative.

Retain $3\le l\le R^2$. Choose
$$
       T=B^4,\qquad \eta=c_0 R^{-2},\qquad \alpha=1/R
$$
with $c_0>0$ sufficiently small absolute. Fix all but
three consecutive particles in the box. Interpolate the
original amplitudes multilinearly on unit cubes in the
three physical coordinates. Write $z$ for their mean,
$r,\theta$ for polar coordinates in their ordered
relative wedge. Take
$$
   \alpha<\theta<\pi/3-\alpha,\qquad T<r<2\eta J ,
$$
and require $z$ to be at distance at least $10\eta J$
from the box ends and every fixed spectator in the box.
Use all legal spectators, with padding of two sites
from each box end for safety. Require the three slots
to have their actual rank among the spectators, so
given the spectators and $z$ the rank is unique.
Every interpolation cube is legal and the triple is
isolated. An edge changing a particle cannot be used
by two different triples, because each participating
particle is within $4\eta J+O(1)$ of both partners
and further from all spectators. Distinct fixed
backgrounds for the same triple use distinct edges.
Only the bounded interpolation multiplicity in the
three variables remains, paid by the average over
parallel edges exactly as in (G).

Integrate using $dz\,d\theta$ and counting measure on
the spectator configurations, summing also over all
retained counts and ranks. Write $A_{\rm in},A_{\rm out}$
for the averages of the original interpolation with
normalized weight $r\,dr$ over $[T,2T]$ and
$[\eta J,2\eta J]$ respectively. The mean tagged
energy in a box is $Jm$. Equivalently, tile a ring
and sum the disjoint edge bounds before dividing by
the number of boxes. The radial inequality gives
$$
  BJ^3 m\ \ge\
     h\sqrt3(1-O(1/R)) J^2
       \|A_{\rm out}-A_{\rm in}\|^2-o(1),\qquad h=u_c-4 .
$$
Indeed $dx_1dx_2dx_3=\sqrt3\,dz\,r\,dr\,d\theta$,
the radial logarithm is at most $B+O(\log B)$, and
every retained difference is at least a constant
times $T/R$ sites from both insertion ends. Thus (8)
of [the contact proof](CONTACT.md) gives the coefficient
$h$ up to an $O(1/R)$ relative error, by replacing
the residuals with raw differences. The omitted
profile tails are exponentially small in $T/R$,
even after multiplication by $B J^3$ and polynomial
factors in $R$. For example the sum of the squared
end amplitudes per site is bounded by $C d$. An
empty background cannot occur for a retained triple.

The squared inner norm times $J^2$ is at most
$C J^3 m\log T$ by the triple estimate (15) at
radius $6T$, with its $T^2$ canceled by the radial
average. This bound counts triples with multiplicity.
For the outer average let $A_0$ be the corresponding
constant-mode amplitude. Write $\delta_l$ for the
squared projection error at count $l$. Jensen
interpolation gives in each such sector
$$
 J^2\|A_{\rm out}-A_0\|_l^2
      \le C\eta^{-2}l\,\delta_l .
$$
Here the multiplicity for **values** can differ
from that for edges. A word can contribute to
several isolated triples but there are at most
$l$ choices, each with bounded interpolation
multiplicity. The factor $\eta^{-2}$ results
from the outer area and the $J^2$ multiplier.

Use the squared norm inequality with relative loss
$1/R$ for $l\le M_0R$ and $1/8$ above. The inner
error costs at most $C R J^3m\log T$. The outer
error totals at most
$$
 C \eta^{-2} R^2\sum_l\delta_l
       \le C R^6(R^3/B+R\lambda)=O(R^2).
$$
Indeed $l$ times the inverse relative loss is
$O(R^2)$ throughout, and $R^7\le B$.
For $A_0$ the count-$l$ squared norm times $J^2$
is at least
$$
   (\pi/3-2\alpha)(1-C l\eta-C l^2/J)
               l(l-1)(l-2)\|v_l\|^2 .
$$
There are at least
$(1-C l^2/J)J^{l-3}/(l-3)!$ allowed ordered
spectator choices by sampling independently and
excluding coincident, adjacent and boundary sites.
The available measure for their triple mean is at
least $J(1-C l\eta)$. The amplitude square contributes
$l!/J^l$. Replacing $\|v_l\|^2$ by the actual probability
costs at most $R^6\sum_l\delta_l=O(R^2)$. On the lower
range all relative losses total $O(1/R)$ and replacing
the falling factorial costs $O(R^2)$. On the higher
range choose $c_0$ small enough to retain more than
half the coefficient after all losses, for large $R$.
Since $h\sqrt3\,\pi/3=C_3$, this proves (BX3).

## Tails and conclusion

For every $a\ge 6$ one has
$$
             \mathbb E[N;\ N>a]\le C R^3/a^2 .
$$
Indeed on such a box a fixed fraction of its
consecutive triples have span at most $8J/a$,
since the spans sum to at most $2J$. Apply (15)
of [the exclusion proof](EXCLUSION.md) in the
bulk with this radius rounded up and multiply by
$J$. The logarithm is $O(B)$ and we may assume
$a\le J$. Consequently
$\mathbb E[N^2;\ N>R^2]=O(R)$ by dyadic summation.
Bounded $R$ in (BX1) follows from the same estimate.

Write $P=wp-C_3p^3$. On $0\le x\le M_0$,
$$
     C_3 x^3-wx+P=C_3(x+2p)(x-p)^2 .
$$
On $x>M_0$ we may replace $C_3$ on the left by
$C_3/2$ and still bound the expression below by
a fixed positive multiple of $(x-p)^2$ by taking
$M_0$ sufficiently large. Apply these estimates to
$x=N/R$. The linear cost of $N>R^2$ after multiplication
by $R^3$ is $O(R)$ by the tail estimate. Combining
(BX3) and (BX2), with $\mathbb E N=J\rho$ and
$J\lambda=R+O(\lambda)$, proves (BX1). Taking
$R=B^{1/7}$ in the lower energy bound and using
the same entropy estimate also gives the pressure
upper bound for equilibrium states.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
