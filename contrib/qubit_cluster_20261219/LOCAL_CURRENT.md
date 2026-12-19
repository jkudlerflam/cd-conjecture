# Localizing the tilted current by the ordered spacings

**[Proved.]** This gives a version of the [circulation
estimate](CIRCULATION.md) with no factor of particle
count and a local first-order term. It is designed for
the bulk energy on the [small-angle resonance](RESONANT_ANGLE.md).
Fix an integer $m\ge8$. Use the weakly ordered line
coordinates $y$, $W$ and $G=f/W$ as in (X), and let
$B_c$ be the positive constant of [(AB)](FIRST_CLUSTER.md).
For compactly supported arrays there are real local
coefficients $a_i(y)$ such that
$$
 \begin{aligned}
 \mathcal I[f]
    &=\sum_{y,i} a_i(y) W(y)^2
                \operatorname{Im}\{\overline{G(y)}\nabla_i G(y)\}
                                              +O_m(\mathcal M_c[f]),\\
 |a_i(y)|&\le C_m\sum_{|l-i|\le d_m}
                         \frac1{1+y_{l+m}-y_l},
                      \qquad d_m=20m .                          \tag{BA}
 \end{aligned}
$$
Sum over forward unit edges staying in the chamber.
Indices in sums must exist. The value of $a_i$ depends
only on coordinates within $d_m$ indices of $i$, including
the presence of ends. In the denominator estimate one
may in fact restrict to spans with **both** endpoints
in that range. Errors are uniform in the particle count
and $c$ near 1. The coefficients measure a local density
averaged using $m$-step spacings.

## A weighted square filling

Fix the sorted spectator list $s$ with two tags deleted,
as in (Z). On the integer line put
$$
   D_s(t)=\sum_l\frac{\mathbf1_{s_l\le t\le s_{l+m}}}
                          {1+s_{l+m}-s_l},\qquad
    X_s(p,q)=m^{-1}\sum_{p\le t<q}D_s(t)\quad(p\le q).
$$
Each valid summand of $D_s$ has total mass one.
Use a nondecreasing smooth function $\zeta$ zero
through 1 and one from 2 onwards. In the square
representation of the current at lower-left corner
$(p,q)$, $p<q$, the multiplier apart from $W(s)^2$
for $\mathcal I/2$ is
$$
             K(q-p)=\sum_{j=1}^{q-p} b'_j .
$$
Use counterclockwise orientation. Its lower and right
boundary edges are exactly the staircase in (Z).
The remainder in that formula is $O(\mathcal M_c)$
by the [sharpened preimage count](SHARP_COUNT.md#the-exact-corner-terms-of-the-circulation).

Replace the multiplier by $B_c\zeta(X_s(p,q))$.
The change in the summed circulations costs at most
$C_m\mathcal M_c$. Indeed $K(l)-B_c$ decays exponentially.
Also if $X_s(p,q)<2$, there are fewer than $3m$ spectator
entries in $[p,q)$, since every complete consecutive
group of $m+1$ inside contributes unit mass before
division by $m$. For any given sorted edge of the square
there are at most $C m$ choices of the other distinguished
**value** in this latter case. To see it, the other
corner coordinate is on one side of the changed
integer, with fewer than $3m$ strictly intermediate
spectator entries up to a unit endpoint adjustment.
Thus it is one of the nearest $3m+O(1)$ distinct values
on that side, allowing the adjacent unit shift.
For the exponential error the corresponding sum over
distances is bounded, since the edge and offset fix
the entire spectator list for each choice of square
side. Now use the squared edge bound for each circulation,
the bounded weight ratios and (X).

## Taking the boundary of the new filling

The coefficient of a horizontal edge from $(p,q)$ to
$(p+1,q)$ is
$$
        B_c\big[\zeta(X_s(p,q))-\zeta(X_s(p,q-1))\big],
                    \qquad q\ge p+1 .
$$
For a vertical edge from $(p,q)$ to $(p,q+1)$ it is
$$
        B_c\big[\zeta(X_s(p-1,q))-\zeta(X_s(p,q))\big],
                    \qquad q\ge p .
$$
Extend by zero at equal square coordinates using
$\zeta(0)=0$. Internal edges have cancelled by
subtraction, valid because $G$ has finite support.
For each such edge sorting to $y\to y+e_i$, add
the coefficient times $2 W(s)^2/W(y)^2$ to $a_i(y)$.
This is a direct prescription for the coefficients.
The imaginary part is the nearest current since the
term with $|G(y)|^2$ is real.

We detail a minor simplification at tied entries to
keep the index range uniform. Set the coefficient
to zero whenever some consecutive triple within
$20m$ indices of $i$ has span at most four at either
end of the edge. Before this deletion the coefficient
has absolute value $O_m(1)$ even at ties. Indeed a
nonzero difference requires the smaller $X_s<2$,
so the number of possible distinct partner values
is $O(m)$ as above. The error from deletion is
$O_m(\mathcal M_c)$ by the weighted triple estimate.
To charge both endpoint masses one can enlarge the
span threshold by one. Each triple pays for at most
$O(m)$ incident indices.

For completeness, on the remaining edges every place
within the inspected rank range has multiplicity at
most two. A nonzero coefficient needs fewer than
$3m$ spectators in $[p,q-1)$ or $[p,q)$. Hence the
distinguished partner, including a possible tie or
one lattice offset at the endpoints, is within $3m+10$
indices. If there were more, an interior tie hiding
these ranks at an endpoint would already trigger the
triple test, or at least $3m$ entries would lie in
the indicated interval. To evaluate $X_s$ for these
two values one needs at most $m$ additional ranks
on either side, plus endpoint ties and the two
deletions. All are inside $20m$. The same applies
to the ratio of the two products $W$, since only
gaps touching a deletion and the bridges across it
are relevant. For each partner value, the orientation
and the changed integer determine the spectator list
uniquely. Thus this construction uses only the claimed
rank range. The two differences are bounded by a
constant times $D_s(q-1)/m$ and $D_s(p-1)/m$,
respectively. Each denominator there spans at least
$m$ index steps in $y$, so dominates one of the
denominators in (BA). This proves the estimate.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
