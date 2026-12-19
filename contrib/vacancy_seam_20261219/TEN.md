# Selecting material cells in two ten-state mobile chains

**[Proved, via (37).]** For each of the two Hamiltonians
below take the literal one-vacancy lift. For every one
of the nine material letters $a$, put the hopping
$-t(|aV\rangle\langle Va|+\mathrm{h.c.})$ in the bond,
and include $J h_9$ on occupied pairs only, with both
onsite halves inside the block. There is just one new
vacancy letter V. Thus microscopic $d=10$, with a uniform
Hermitian nearest-neighbour bond. Work at fixed occupied
count $N$, minimizing over all other sectors, at half
filling or under the density hypothesis of
[(27)](RESERVOIR.md). An occupied chemical potential is
constant at this count.

Fix a member and all material couplings first. Then take
$J/t>0$ sufficiently small and fixed, and $L$ sufficiently
large. When $b\mid N$, every ground state has the intended
length-$b$ live cells in material order. More precisely,
on the cover every pattern with boundaries and $k$ wrong
cells lies above the correct pattern by at least
$$
               \tfrac{\alpha}{10} J\sum_{\rm wrong} D_i
                        \ \ge\ \tfrac{\alpha}{10} J k\gamma .   \tag{41}
$$
Here $D_i$ is the isolated material energy of the cell
minus its length times the selected isolated density $e$,
and $\alpha=1/2-2/\pi^2$. Boundary-free sectors cost
a positive amount per particle. These statements survive
on the physical ring with additive $O(t/L)$ error. For
incompatible counts, any sector within a sufficiently
small fixed multiple of $J$ of the minimum has at most
$b-1$ wrong cells and a bounded total wrong length.

This establishes a thermodynamic sector gap at compatible
count for both models. It does not compute the needed
$J/t$, transfer a frozen band certificate to the interacting
mobile spectrum or establish a Virasoro charge. Material
order alone gives no Bragg peak in physical space.

## Two distinct inputs

* **Original bond.** Use the corrected
  [mobile matrix](../markerless_d9_d10/bond10.py) with
  contact onsite terms and the hypotheses of the
  [unbiased frozen comparison](../unbounded_c_translation_review_20261207/FROZEN_NINE.md).
  In particular use unit walks and left switch,
  $|t_d|\le1$, $D,K,f\ge0$ and $\Delta-2\ge |g|+f/2$.
  With $b=n+1$ use its midpoint price $\nu$ and
  $a_l=2-2\cos(\pi/(l+1))$. For live cells put
  $F_l=\nu-2+a_l$, $e=F_b/b=(a_{b+1}-a_{b-1})/2<0$
  and $\gamma=(a_{b-1}-2a_b+a_{b+1})/2$. The original
  published members $n=9,10,11,12,14,16,20$ satisfy
  the conditions including the port bound below. The
  finite root certificates for this schedule stay at
  these members.
* **Modified bond.** Lift the [biased clock with L1
  readout](../markerless_all_n_20261118/model.py), using
  its own [isolated-cell hypotheses and prices](../markerless_uniform_matching_20261118/DEFECTS.md).
  In particular $0<q\le1/4$, $0<w\le1/2$, $\Delta=3$,
  $D,K,h_L\ge0$, $|g|,|t_d|\le1/4$, bias one and
  $\nu_{\rm head}=1+q^2-(n+2)E_n$ for that clock.
  For length $l=m+1$ put $F_l=E_m-(n+2)E_n$,
  $e=-E_n<0$ and $\gamma=E_{n+1}$. This selection result
  holds for each $n\ge1$. Its frozen
  [arbitrary-size leading-band proof](../markerless_all_n_20261118/README.md)
  concerns this second model only.

In each case require $5B<\gamma$ for
$B=\sqrt2|\lambda|$, and take $D_i=F_l-le$ on live
cells. A dead cell has nonnegative isolated minimum and
$D_i\ge l|e|$. The two linked isolated-cell arguments
give $D_i\ge\gamma$ for every wrong cell. In fact
$D_i\ge c_b l$ on wrong cells for some $c_b>0$ at
the fixed member. For live cells this follows from
$e<0$, the uniform lower bound on $F_l$, and positivity
on the finitely many shorter wrong lengths.

## The comparison

The boundary flag on an occupied pair is
$1_{\{\text{left not L}\}}1_{\{\text{right not R}\}}$.
The flags and individual LR indicators are invariant
in material order. This follows for the moving head
because $L_aH\leftrightarrow H R_a$ preserves the two
outside flags and neither pair has a boundary. The
remaining terms preserve orientations. Hopping through
a vacancy preserves the whole ordered word. Thus the
two frozen decompositions still apply to **each**
contact matrix. Between consecutive boundaries there
is one live cell $L^* H R^*$ or one dead interval
$L^+R^+$ with fixed LR position. The switch and closing
rail link at an edge of a live cell have identity on
the neighbouring cell, as does the left bias when
present. The two halves of an onsite term can be
assigned to their own factors on their original bonds.
Only a port of norm at most $B$ couples cell factors.
A dead cell has no active port. With no boundaries
the ring is entirely L or entirely R.

Select $k$ wrong cells whose total length $m$ is a
multiple of $b$. Leave all others in order and replace
the selected cells by $m/b$ correct cells together
at the first removal. Cut at most $2k$ ports incident
on the removed cells, and at most $2k$ ports on new
joins and the ends of the replacement chain. The
replacement has isolated energy at most $m e$ by the
neutral empty-data product, with zero expectation on
each mutual port. The entire retained sum agrees on
both sides, and the exterior arrays agree in order
away from $m+O(k)$ positions by the preceding bond
check. Hence [(37)](DEFECT.md) gives
$$
  E_{\rm old}-E_{\rm new}
       \ge J\bigg[\alpha\Big(\sum_{\rm selected}D_i-4kB\Big)
                                     -\eta m\bigg].            \tag{42}
$$
Since $4B<4\gamma/5$ and $\sum D_i\ge c_b m$,
the right side exceeds $\alpha J\sum D_i/10$
for small enough $s$ and large rings. At compatible
count select all wrong cells. For boundary-free
patterns compare the free kinetic minimum with the
same free charge state tensored with the product of
correct neutral paths. The energy gain is
$J N(\alpha|e|+o(1))$. This proves (41).

For general $N$, a reference layout of correct cells
and at most one live cell of length $b+r$ suffices,
where $0\le r<b$ is the remainder. The same extensive
gain up to $O(J)$ excludes boundary-free patterns.
Among $b$ wrong cells there is always a nonempty
subcollection of total length divisible by $b$ by
prefix sums. Apply (42) to obtain the bound of $b-1$
on their count in the stated window. If any wrong
cells remain, replace all of them by correct cells
and at most one cell of length $b+r$ for $m\ge b$.
Their new isolated energy is at most $me+C_b$ by
the empty-data product. Thus (42) with an additional
$-\alpha J C_b$ gives the total length bound. The
case $m<b$ needs none. Finally use the
[cyclic estimate](../tagged_vacancy_20261218/INTERVAL.md)
on each family of rotations. In particular there is
no inference of distinct physical vacua from choices
of the starting material label.

Codex GPT-6, 2026-12-19. Analytic proof, no independent
review. No numerical input beyond the cited parameter
bounds.
