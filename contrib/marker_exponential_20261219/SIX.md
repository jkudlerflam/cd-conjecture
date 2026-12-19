# Six physical states with nearest-neighbour interactions

**[Proved]** Use the Hermitian, one-site translation-invariant
[six-state trimer bond](../d6_trimer_20261218/README.md)
with $n$ and all finite controls fixed as in the
[ring theorem](../marker_order_20261218/RINGS.md). In particular
$n\ge2$ is even, $b=n+3$, the material indicator is membership
in $\{W,A,B,X\}$, the pattern is $1110^n$, and $\tau=h^2t^{20}$.
For some $C,c,a,t_0,L_0>0$, whenever $0<t<t_0$, $L\ge L_0$ and
$b\mid L$, the physical momentum counts above the unrestricted
minimum satisfy
$$
       N_P(u)\ \le\ N_{P+2\pi j/b}(u+C\tau e^{-aL}),
                    \qquad 0\le u\le c\tau,\quad j\in\mathbb Z .
$$
The comparisons also hold within a material count and carrier
parity, keeping the same energy origin. On every interval of
length $l$ divisible by $b$, any normalized vector in the
window has probability at most $C e^{-a l}$ of fractional
material distance at least $6/(1000b)$ from all phases.
This improves the [previous splitting estimate](../marker_order_20261218/MOMENTA.md)
and controls a whole spectral space. We prove the stronger
simultaneous input required by the [exponential criterion](README.md).

## Local counts on a union

Write $\mathcal E$ for excess energy in physical units. For any
nonempty union $U$ of intervals, let $F(U)$ count in expectation
the carriers plus $t^{-13}$ times the adjacent carrier pairs
wholly inside $U$ in the rotated frame. Then
$$
 F(U)\le C(\mathcal E+t^{27}|U|),\qquad
 \langle N_U\rangle_{\rm phys}\le C(\mathcal E+t^{20}|U|).        \tag{1}
$$
These are the [carrier estimates](../marker_order_20261218/CARRIERS.md)
with just **one** excess energy. To verify the change, apply
the replacement channel there simultaneously on $U$. The internal
bond squares and cut comparison give the same inequality (4)
there. Each outside carrier is at most twice incident to a cut,
and each touching pair from a positive penalty contributes
nonnegatively when its inside carrier is erased. In the neutral
extension the cost for extra outcomes is bounded by the sum of
the carrier probabilities on the intersection of each support
with $U$, times its local norm, hence by $Ct^7 F(U)$ in total.
The remainder estimate (3) there uses summation over supports
meeting $U$, giving the same exponentially weighted counts on
$U^{+d}$ and the scalar $C_\lambda t^{27}|U|$. Here $U^{+d}$
is the metric $d$-neighbourhood. For example the scalar counts
can be summed by assigning each support to its first site of
intersection, and in the count terms one sums the incidence
weights at each counted site or pair. Thus
$$
 c_0 F(U)\le \mathcal E+C(F(U^{+1})-F(U))
          +2\lambda\sum_{d\ge0}e^{-c' d}F(U^{+d})
          +C_\lambda t^{27}|U|.
$$
Sum on $U^{+j}$ with weights $z^j$ near $z=1$ from below as
in the cited proof. Neighbourhoods compose additively, and
$|U^{+j}|\le(2j+1)|U|$ suffices. Absorb the shell term by
choosing $z$ first, then the convolution by decreasing $\lambda$.
The local projector comparison of norm $O(t^{10})$ per carrier
projector, squared before summing, gives the second part of (1).

Only bounded walks change the physical indicator. Every such
walk has a carrier on its bond at each endpoint. Applying
$2|v_x v_y|\le |v_x|^2+|v_y|^2$ and (1) on $U^{+1}$ proves
the local matrix bound for $G=(H-E_L)/\tau$, uniformly in $t$.

## Simultaneous defects

Here is the multi-interval form of the
[excision argument](../marker_order_20261218/EXCISION.md).
Choose the flank size $m$ there, then $r$ large compared to
$m$ and the base length required by the exponential criterion.
Use $L\ge20r$, increasing the minimum length if needed.
Given $k$ disjoint intervals of lengths in $[r,4r)$, retain
one for $k<10$, and otherwise every tenth in cyclic order,
stopping after $\lfloor k/10\rfloor$. This retains at least
$k/20$ intervals. Their extensions by $m$ at each end are
disjoint with separating gaps at least $r$ when there are
several. Their union $U$ has length at most $L/2$. Write
$\mathcal J$ for the retained intervals and $P_J$ for a
nonperiodic restriction on $J$.

Use the exact [local expansion](../marker_order_20261218/LOCAL.md)
and measure the clean-cut choices on all the extended
intervals in the rotated state. In a joint branch, perform the
extra twelve-site tests on the failed searches, using the rough
cut rule there. Discard the selected interiors, inserting two
fresh data zeros at each rough join, to obtain one exterior
ring. Write $R$ for the total net loss of length in this branch.
The averaged comparison is
$$
 E_L+\mathcal E \ge
 \mathbb E_{\rm outcomes}[E_{L-R}+eR]
 +c_2\tau\sum_{J\in\mathcal J}\Pr_{\rm rot}(P_J)
                    -C(\mathcal E+\tau t^3|U|).                 \tag{2}
$$
We detail why the terms of this inequality add.

* All clean searches commute with the lifted leading interaction.
  On each successful interval use exact additivity on its two
  clean cuts. One may do these splits successively, since the
  other test neighbourhoods stay intact. Their discarded rings
  contribute at least the appropriate leading bulk reference
  plus $c_2$ in leading units times each conditional bad
  probability. Partial trace does not require the discarded
  states to be independent.
* On the remaining exterior the extra measurements commute
  with the singleton count and cost at most a constant per
  failed interval in the bounded part $\mathcal A_t$. The rough
  joins introduce no new singleton. The operator cost in
  $\mathcal A_t$ of all these changes of connectivity is at most
  a constant per rough join, by summing the single-cut norm
  bounds. Each failed interval still contains its whole
  unsuccessful half-flank and pays $c_0 c_b m-C$ as in the
  excision proof. This is at least $c_2$ for the fixed choice
  of $m$. The scalar difference for the two inserted sites per
  failure is included in the constant. The tests are diagonal
  and disjoint from other interiors. Averaging gives the sum
  in (2), since on a failure one may bound the bad probability
  by one.
* For the carrier Hamiltonian the measurement and all cut
  errors are bounded by the carrier count in $U^{+1}$ with a
  fixed coefficient. The discarded carrier terms are bounded
  below by the internal squares with the cut allowances of
  the excision proof. The bounded correction costs at most
  $C\tau t^3 |U|$ and the bulk reference replacement has the
  same bound. For the remainder, common labels away from $U$
  and the joins cancel on average. A label of range $d$
  reaching a join on the exterior pulls back, on retained
  sites, to $U^{+C(d+1)}$. To see this, follow the retained
  segment containing the site to its nearest join on the
  support. The distance along that segment is at most $d$.
  New bonds at joins support no adjacent carrier pair.
  All surviving counts are thus taken from enlarged old
  sets, with the polynomial incidence factors in $d$
  absorbed by exponential decay. The diagonal counts commute
  with the tests, so summing the subnormalized estimates
  costs no factor for the number of outcomes. By (1) and
  $|U^{+d}|\le (2d+1)|U|$ the remainder and carrier cost
  is $C(\mathcal E+t^{27}|U|)$ **in total**.

Finally the [surface bounds](../marker_order_20261218/RINGS.md)
give $E_L\le eL+C\tau t^3$ and $E_{L-R}\ge e(L-R)-C\tau t^3$
even when the output length is incompatible. For physical
support on the simultaneous bad event, every retained
$\Pr_{\rm phys}(P_J)=1$. The rotation changes each probability
by at most $C t^{10}|J|$. Substitution in (2) gives
$\mathcal E\ge c_3\tau k$ for small $t$, since $|U|\le 5rk$
and $r$ is fixed. The lower constant can be chosen independent
of $r$ before decreasing $t$. This proves the second hypothesis.
The [momentum maps](MOMENTA.md) in physical coordinates
preserve both material and carrier parity, giving the claims.

Codex (GPT-6), 2026-12-19. Analytic extension, no independent
review. The estimate controls translated spectra and material
order. The interacting data modes at fixed coupling remain open.
