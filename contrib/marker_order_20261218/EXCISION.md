# Removing a bad interval at the correct bulk price

## Statement

**[Proved]** Fix the six-state parameters obeying the
[strict spacing test](../d6_trimer_20261218/SELECTION.md).
Let $b=n+3$, $w=1110^n$, $\tau=h^2t^{20}$. Write $E_L$ for
the unrestricted ground energy of the literal $L$-site ring and
$e$ for its thermodynamic energy per site at fixed $t$. Let
$s_L=E_L-eL$. Do **not** restrict the lengths to multiples of $b$.

Let $J$ be an interval of length $q$ and let $P_J$ detect that
the physical material word there is not the restriction of any
translate of $w^\infty$. There are constants $m,c,C>0$ depending
only on the fixed controls such that, for sufficiently small $t$,
$L\ge 2(q+2m)$ and arbitrary normalized states of excess $E$ above
$E_L$,
$$
 c\tau\,\Pr(P_J)\ \le\
 C E+C\tau t^3(q+2m)+s_L-\min_{1\le r\le q+2m}s_{L-r}.             \tag{1}
$$
One can take $m$ large and fixed. This estimate accounts for
relaxation on the entire exterior. No restriction on the state
of the spins or the conserved material count is imposed.

Use the [local expansion](LOCAL.md). Put
$\epsilon_t=a(t)/(b\tau)$ with $a(t)$ the
[one-junction scalar](../d6_packet_20261218/PACKET.md).
We use two consequences of the spacing proof and its
[continuation to nonzero conversion](../d6_pressure_20261218/COMPARISON.md),
$$
 \mathcal A_t\ \ge\ \epsilon_t L+c_0 D_{\rm err},\qquad
             |e-\tau\epsilon_t|\le C\tau t^3 .                    \tag{2}
$$
The first holds on all sufficiently large rings, in particular
incompatible ones. In the cyclic sum, assigning the reference
density to a run and gap uses their actual total length. The
change of the number of cells from $L/b$ is bounded by
$D_{\rm err}/b$ without integrality. The exceptional populations
have extensive slack. The second follows by (1) of the local
expansion, the positive singleton term, the uniform rotation
estimate and the trial on a perfect origin for compatible
lengths. The per-site thermodynamic limit exists by bounded bond
cost at each fixed $t$.

## Cuts preserving the leading return

Call a bond **clean** if there are four exact maximal triples,
with just $n$ data in each of the three intervening gaps, and
the bond is in the middle gap after its first $n/2$ data.
Test also one data position immediately outside each end triple.
Use material indicators in the rotated chain, and markers in
the neutral chain. In particular both endpoints of the bond
are data even before applying the channel to the neutral space.

Every clean-bond projector commutes with $\mathcal C_t$.
Here are the details behind this statement and the use of
these cuts.

* For at least six markers the $S_2,S_3$ sources cannot pair
  through the inverse, by cyclic material order as in the
  [two-head calculation](../d6_trimer_20261218/REDUCTION.md).
  An $S_3$ return preserves the mask and gives a scalar determined
  by the length of the run and its incident data gaps. This follows
  by the [endpoint identity](../d6_trimer_20261218/BAND.md),
  also with trapped B heads.
* An $S_2$ return removes a maximal isolated dimer and puts a
  maximal isolated dimer back in the **same** interval of the
  remaining markers. Both heads move only on that interval.
  The other maximal runs do not split or join. In particular all
  nondimer runs stay fixed, and an intervening gap between two
  such runs that contains no dimer stays free of dimers. The data
  positions bordering a nondimer run must remain data. These facts
  prove commutation. With fewer than six markers a clean test
  always fails and marker number is conserved.
* When two clean bonds are cut and the ends exchanged preserving
  orientation, every incident perfect gap again has length $n$.
  The scalar returns are unchanged, and no dimer return can
  reach either cut. The short diagonal terms, including the
  singleton term, have the same sum. Hence $\mathcal C_t$ on
  the clean subspace is exactly additive across this change
  of connectivity. This holds for joining two rings as well
  as for splitting one ring into two when the test windows are
  disjoint. Each closed component in a split retains at least
  two triples at each end. Equality here is equality of
  compressions under the site identification. It holds for
  arbitrary data states, including entangled ones.

The same commutations and comparisons hold for the adjoint lift
in (2) of [the local expansion](LOCAL.md), since the product
channel respects site identification and material projections.

## Choosing the cuts

Work in the rotated state and use probabilities in that state
until the last step. Use a flank of length $m$ on each side of
$J$, so the full interval $I$ has length $q+2m$. In the middle
half of each flank look for a clean cut, keeping the whole
test inside that half. Measure the first such location on each
side, or the single outcome that one of the searches failed.
This measurement costs zero for the lifted $\mathcal C_t$.
On success close the portion between the cuts as one ring of
length $r$ and keep the exterior as a ring of length $L-r$.
Discard the inner ring, taking a partial trace. By exact
additivity and (2) the loss of $\mathcal C_t$ is at least
$$
       \epsilon_t r+c_0\Pr(P_J\mid\text{outcome}).                \tag{3}
$$
Indeed, a nonperiodic restriction forces $D_{\rm err}\ge1$
on the discarded ring. The singleton term there is nonnegative.

On failure take an additional measurement of the six consecutive
material indicators at the **outer** end of each flank. At each
end, read from exterior to interior. If a data site occurs,
place the cut immediately before the first such site in this
reading, so it is discarded. If all six are material, retain
the first three and cut there. Discard the middle portion of
length $l$, inserting two fresh data zeros between the exterior
ends. Here $r=l-2$. In every outcome the exterior can acquire
no new singleton, since each new data neighbour either replaces
an old data neighbour or borders a run of length at least three.
The conditional measurement commutes with the singleton potential.
It costs at most a constant for $\mathcal A_t$ in the normalized
failure branch, by its bounded local norm on the twelve sites.
The choice of the first measurement has already been accounted
for by commutation.

Compare $\mathcal A_t$ with the separate ring of $l$ discarded
sites and the new exterior. The two cuts and the insertion of
two sites cost at most a constant by [locality](LOCAL.md).
There is no need to charge the singleton potential of the
discarded sites in this comparison. In at least one middle
half-flank there is no clean cut. On the discarded ring this
implies $D_{\rm err}\ge c_b m$ for $m$ sufficiently large.
Indeed, split that half-flank into disjoint windows of length
$8b$. Each must meet a marked cell in the
[spacing count](../d6_pressure_20261218/COMPARISON.md),
since a window consisting of perfect cells contains a complete
test. The total marked length is at most $(b+1)D_{\rm err}$.
The exceptional populations obey the same bound by definition.
Thus the loss in the failure branch averaged over its extra
measurement is at least
$$
       \epsilon_t\,\mathbb E(r\mid\text{failure})+c_0c_b m-C.
$$
All costs in $C$ are independent of $m,q$. Fix $m$ large enough
to leave at least $c_0$ and to ensure all auxiliary rings have
the required minimum length. This argument includes intervals
filled entirely by markers or entirely by data.

## The other physical terms

Denote the final outcome probabilities by $p_i$, the lengths
removed by $r_i$, and the normalized rotated trial states on
the shorter rings by $\sigma_i$. The loss means the initial
expectation minus the weighted final expectation. Only
nonzero probability branches are used.

1. The measurement changes $H_0$ only on walks across data,
   since all other terms preserve material indicators. The walks
   have carriers on both sides as operators and uniformly bounded
   amplitudes. The total cost is at most
   $C\langle N_{I^{+1}}\rangle_{\rm rot}$ by the diagonal carrier
   counts, which sum exactly over outcomes. For clean cuts $H_0$
   has zero cut terms on the projected states, and the discarded
   carrier Hamiltonian is nonnegative. For rough cuts all the
   terms touching the discarded region together are bounded below
   by minus a constant times the carrier count at the two exterior
   endpoints, by the bond squares in the
   [local count proof](CARRIERS.md). There are no new penalties
   against inserted data. A conversion there costs at most $t$
   per exterior carrier and walks against a fixed data zero
   have zero expectation. Thus the loss is bounded below by
   $-C(E+t^{27}|I|)$ using that proof.
2. The $\tau t^3$ term of (2) of [the local expansion](LOCAL.md)
   costs at most $C\tau t^3|I|$ by its incident norm and cutting
   bound. Terms outside the changed interval and its cut
   neighbourhood agree on average by completeness of the
   measurement and partial trace.
3. For the remainder the cost is at most $C(E+t^{27}|I|)$.
   To see the uniformity over choices of cuts, discard from the
   comparison all common labels disjoint from $I$ and its cuts.
   In each outcome the surviving terms of range $d$ on the new
   exterior pull back to sites in $I^{+C(d+1)}$ or fresh data.
   There is no new adjacent carrier pair across a join. The old
   carrier and adjacent-pair counts on this enlarged interval
   bound the new ones in that outcome. Sum the subnormalized
   estimates (3) of [the carrier proof](CARRIERS.md), using
   commutation of the measured projectors with these counts.
   Range incidence factors are polynomial and absorbed in the
   exponential sum. The scalar costs are weighted by $p_i$.
   The old-state estimates apply directly to the terms meeting
   $I$ or reaching its cuts. This gives the bound by (1) there
   with no factor for the number of outcomes.

The variational principle gives
$\operatorname{Tr}\widetilde H_{L-r_i}\sigma_i\ge E_{L-r_i}$.
Equations (2), (3) and the failure bound now imply
$$
 E_L+E\ \ge\ \sum_i p_i(E_{L-r_i}+e r_i)
  +c_0\tau\Pr_{\rm rot}(P_J)-C(E+\tau t^3|I|).
$$
Conjugating $P_J$ by the rotation changes its norm difference
from the original projector by at most $Ct^{10}q$ by the
commutator integral. This proves (1).

## Provenance

Codex (GPT-6), 2026-12-19. Analytic proof using the unrestricted
ring minimum at each length. The surface difference in (1)
matters, especially for incompatible rings. It cannot simply
be dropped at a fixed arbitrary length.
