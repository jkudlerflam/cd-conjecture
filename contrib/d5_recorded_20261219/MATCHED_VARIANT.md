# Fixed-coupling marker order and spin matching for the nonresonant variant

**[Proved.]** Use the original upper penalties of the
[five-state bond](README.md) with both changes in the
[all-even theorem](ALL_EVEN.md). For any fixed even
$n\ge2$ choose $t$ sufficiently small at $n$ and
$a,u$ as in (33). Use the same price $\nu$ and the
adjusted $D_*$. The following statements hold.

* With sufficiently separated **fixed finite** controls
  in the order of [(10)](ORDER.md), all its conclusions
  hold. This includes the W Bragg mass at $2\pi/(n+6)$,
  the positive price on incompatible rings and exponential
  accuracy of the momentum copies of low levels. No
  microscopic sector restriction is used.
* Hold $n,t,a,u$ fixed. In the simultaneous limits and
  with the precision choices of [the matching proof](MATCHING.md),
  its comparisons (12)–(16) hold with the spin reference
  below. In particular physical intervals of $(n+6)\ell$
  sites have entropy $(n/6+o(1))\log\ell$ under the
  excess-energy and length conditions in (16). These
  conclusions include both the generic nonresonant
  family and the tied schedule (34) at sufficiently
  small fixed $t$. The stated independence properties
  apply only under the parameter qualifications there.

The proof below concerns the 38-pair bond. For the 37-pair alternating upper penalties see
[the separate proof](ALTERNATING_LIMITS.md). Marker order and a simultaneous limit of
the low spectra still leave the interacting charge at
fixed coupling open.

## Changes in the local rotations

Set $b_0=n+6$, $x=M^{-1/2}$, $\omega=Sx^4$ and
$\delta_s=\omega t^4$ as in (12). Write $\eta=a-4$.
The only order-one change is
$\eta F_c=\eta(N_C-N_{AW}-N_{WB})$. It is diagonal and
counts a subset of the carriers, with coefficient
$0\le\eta\le t^8$. The term at $x^4$ changes by the
counterterm $-2\eta d_*N_{WW}$ and replacement of the
bit term with $-S u\sum(XY+YX)$. These are fixed
bounded-range additions at the stage of the
[upper gates](LOCAL.md), so their circuit errors fit
the same arbitrarily small local tolerance when taking
the upper limits at fixed lower scales.

At the [wall rotation](WALL.md) use $A_z+\eta F_c$
in the same expansions. Since $F_c P_0=0$, its
contribution to the first-release generator is zero.
It preserves every word test. In particular it cannot
affect the degree-two source or the wrong-bit test.
In the degree-four compression $T^\dagger A_z T$ there
is one counted carrier on each of the first four rows
of [(6)](SOURCE.md), none on the other two. The sum of
the extra diagonal returns per marker is $2\eta d_*$
also at finite $z$, canceling the adjusted counterterm.
The finite-$z$ correction to the left record and the
extra costs on empty tapes therefore stay unchanged.
The new bit term compresses directly at degree four,
flipping both bits wherever it acts nontrivially.
Any flip of a required guard is killed by $P_c$.

For the [last rotation](ORDER.md#the-remaining-active-inverse),
replace each $K_i$ by $K_i+2\eta I$ on its two-leg
space. The extra contribution is precisely from two
free carriers. Each modified diagonal lies between
8 and $8+4t+2t^8<12$ for small $t$, so the absolute
row and column bound $4/5$ on $I-(K_i+2\eta I)/12$
is preserved. The open residual, its degree-four
closure and the number of incident centres have the same
bounds as in (11). The zero-mixing scalar comparison
is unchanged. Each altered leg differs from the zero
case by $O(t)$ in local row and column sums, including
the $\eta$ shift. The normalized internal bit entries
cost at most $2u\le t^4$ per edge. Free-carrier prices
have only increased. Thus the [five local payments
and capped spacing test](ORDER.md#complete-local-price-accounting)
retain their positive margins with the same order of
choices, shrinking the upper bound on $t$ at fixed $n$
if needed. All tests and commuting positive balances
are the original ones. This proves the first assertion
by the same local criterion and momentum comparison.

## Reference and limits

Let $R_{a,t}$ be the ideal negative pair return divided
by $S$ on perfect tapes, with scalar $a$ in both legs.
Set $c_{a,t}$ equal to its normalized trace, so
$c_{a,t}=-F_n+O(t)$. Replace the scalar per cell and
the dimensionless periodic spin reference in (12) by
$$
 \begin{aligned}
  a_{\rm cell}&=\omega(\nu/S+c_{a,t}),\\
  X_{a,t,u}&=\sum_{\rm junctions}(R_{a,t}-c_{a,t}I)/t^4
                -(u/t^4)\sum_{\rm internal\ edges}(XY+YX).
 \end{aligned}
$$
The norms per cell stay bounded at fixed $n$ as $t$
decreases. Indeed the nonconstant part of the return
needs a turn and a flip on each leg with a uniform
path gap, and $u/t^4\le t^4$. For precision $\xi$
take $1/(1+z)\le\xi$ and the remaining scales as
in (12). The two-leg inverse identity for the finite
record change has the same bound by the increased
diagonal. All other local errors can again be made
$\le C\omega\xi$ per centre, retaining the full
new spin term on matched junctions. The joining cost
is $O_n(1)$ per missing cell in spin units, absorbed by
the uncovered-site price for small $t$. This gives
the full-space and compression bounds of (12), and
therefore the same trace comparison and (13).

The new beta path has coefficient $u/t^4>0$ and is
invertible at even $n$. On alpha, the [arc argument](ALL_EVEN.md#physical-reduction-and-cost)
gives definite derivatives on all zero spaces and
total multiplicity $2n$. For fixed $a,t,u$ this yields
the level count $C_{n,a,t,u}(1+Jh)$ within energy $h$
of zero, the piecewise analytic sea and the same total
projector jump rank as in (14)–(16). Thus the free-energy
drop uses the new actual velocities,
$A=\pi\sum_i |v_i|^{-1}/24$ in the units of (14).
The centred level and trace comparison uses
$J^2\xi/t^4\to0$. For the physical interval result use
$\ell(\sqrt{\varepsilon+\xi/t^4}+1/J)\to0$ and the
same record measurement and spin covariance argument.
These steps use the nonzero beta gap and velocities
**at the chosen parameters**. No uniform estimate as
$u$ or $t$ tends to zero is claimed.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.

The local checks in [low.py](low.py) now allow the
common leg energy to vary. Run `python3 low.py --mass 5.25`
with NumPy here, about one second. The [output](low_variant.txt)
checks the price cancellation and source entries at a shift
larger than (33) to make the change visible. This exercises
the local identities alone. The default still reproduces
[the original calculation](low.txt).
