# Five-state order and spin matching with the alternating switches

**[Proved.]** Take [bond (8)](ALTERNATING.md), at each fixed
even $n\ge2$, either with the original lower terms or with
both [changes (33)](ALL_EVEN.md). Use the same prescribed
price in each case. In the latter version there are **37
reversible matrix-unit pairs**, 16 diagonal bond positions and
three site prices. There are eight real controls including
$a,u$ before ties, six under (34). The former version has
38 pairs and six controls. In both, the $BW,WA$ to $A0,1B$
entry ratio is $U$ even after removing constants, telescoping
terms and the overall energy scale. The small data coefficient
adds a further hierarchy.

Choose $t>0$ sufficiently small at $n$. With $b_0=n+6$,
$\omega=S/M^2$ and $\delta_s=\omega t^4$ use the following
order of choices.

1. Choose $M$ large and then the [four upper
   controls](ALTERNATING_LOCAL.md) sufficiently separated,
   all finite and independent of length. On unrestricted
   physical rings the full [order statement (10)](ORDER.md)
   holds. This includes the excess at least $c\omega$ above
   the bulk line for incompatible lengths, the W Bragg mass
   $4\cos^2(\pi/b_0)/b_0^2+O_n(t)$ in compatible invariant
   ground limits and exponential replication of low levels
   across the $b_0$ momentum shifts.
2. For arbitrary precision $0<\xi\le t$ choose these same
   controls sufficiently far in their indicated limits at
   fixed spin parameters. On $L=b_0J$ use exactly the
   reference of [(12)](MATCHING.md) or the [modified spin
   reference](MATCHED_VARIANT.md#reference-and-limits),
   respectively. Then (12)–(16) and the [physical subspace
   and translation estimates](STATES.md) hold. In particular
   the physical thermodynamic free-energy drop per $b_0$
   sites is
   $$
      \left({\pi\over24}\sum_{i=1}^{2n}|v_i|^{-1}+o(1)\right)
        {T^2\over\delta_s},
                \qquad \sqrt{\xi/t^4}\ll T/\delta_s\ll1 ,
   $$
   with the velocities of that reference. At $J^2\xi/t^4\to0$
   the centred low levels and partition sums match $b_0$
   copies. For invariant states within $J\delta_s\varepsilon$
   of the ring minimum,
   $$
      S(b_0\ell)=(n/6+o(1))\log\ell,\qquad
      1\ll\ell,\quad
      \ell(\sqrt{\varepsilon+\xi/t^4}+1/J)\to0 .
   $$
   The Gibbs version uses $T/\delta_s$ for $\sqrt\varepsilon$.
   Compatible thermodynamic limits can be taken first.
3. The [physical perturbation statement](ROBUST.md) holds
   with $\kappa=0$ for both choices. For example, when $n\ge10$
   one may add an arbitrary translated Hermitian physical bond
   of norm at most $\delta_s |r|$ and use the thermal,
   level and entropy conditions there with
   $\lambda=\sqrt{\xi/t^4}+|r|$.

These are moving spin limits with leading Virasoro charges
$c_L=c_R=n/2$. Mode independence retains the parameter
conditions of (33)–(34). The interacting CFT at fixed
couplings remains open.

## Proof

Use the [uniform high rotation](ALTERNATING_LOCAL.md).
Specify the two subsequent generators first on regular
words as in [the wall proof](WALL.md) and
[the two-leg proof](ORDER.md#the-remaining-active-inverse).
Use $R$ at $z=1$ throughout and use **the full** $2tJ_\infty$
contact. The latter removes both the scalar correction in
the first proof and the lowering of the left leg in the
second. Use the same capped radius $r_{\rm cap}$ for the
two-leg inverse as there, chosen large at $n$ before $t$.
Require bracketing bits and exclude W runs of length at least
four inside each gate at either endpoint. These are fixed
range choices independent of the high cutoff $K$.

Here are the checks that this prescription preserves the
coefficient identities.

* Each [first image](SOURCE.md#all-first-returns) has a
  half-released dimer or a triple or, after a record switch,
  two singletons. Neutral inputs are intact guarded dimers
  separated by at least two bits. No excluded run occurs.
  Thus the columns of $T$ and $ZT$ in the wall proof are
  unchanged. The wrong-bit test uses $Z\ge F$ with the
  **modified** bare prices and the same first columns.
  The inverse on a wrong-bit pair still has norm at most
  one. The correct releases have exactly the eigenvalues
  of (6), since $\ell$ in $Y$ was set using $z=1$.
* The two-leg emission on $P_c$ and all its propagated
  states have only two-site W runs. All tested columns
  are retained. The extra cutoff in each gate commutes
  with every diagonal bare-run correction since no such
  run fits in a changed interval and the outer bits are
  fixed. Thus these corrections enter only the bad-wall
  price. All powers of the two lower rotations used on
  clean states satisfy the same commutator identities.
  Indeed those identities use $ZT P_0=A_\infty P_0$,
  $P S'P=0$, $P L_1 T P_0=L_1 T P_c=0$ and the two-leg
  source and inverse on $P_c$. The restrictions preserve
  these and the adjoints. Buffers for the generators are
  needed only for these short rules. The longer high-error
  terms already have their own payments.
* With (33), add $(a-4)F_c$ at order one, shift the
  two-leg diagonal by $2(a-4)$ and use the new data
  term as in [the carrier calculation](MATCHED_VARIANT.md).
  The four carrier returns still cancel the change of
  $D_*$. The geometric row and column bound $4/5$ is
  valid with the full contact. The contribution of the
  normalized data term at unmatched cells is $O(t^4)$.
Now take $K$ large compared with these ranges as in the
high proof. Every bad W can still receive $M$ before the
[wall payments](WALL.md#leading-positive-prices). For
$k\ge4$ the modified bare price divided by $k$ is at least
$3+2/k-8/(k(k-1))>2$. For one or two guards it is at
least $3-6/k\ge3/2$. The extra high payment of $M/2$
per designated W fits, including on the all-W ring.
There is a local way to make this allocation. On bare
runs through length $K$ split the displayed total equally.
On other runs of length at least four start with three
per W and $1-4[{\rm guard}]$ per end, transferring $3/2$
from the nearest interior site to each guarded end. The
two interior donors are distinct. Shorter runs use the
previous prices without extra payment. A designated W on
a regular neighbourhood lies on a run of length at least
$K/3-2$. Discrepancies at irregular neighbourhoods are
covered by the high tests.

The positive balances from the high proof and $MR$
commute with the detector. Use the [local cost
criterion](DETECTOR.md) with the grouped payments in
that proof. All constants for the range and the incidence
of the additional terms are fixed before $t$. In particular
the normalized spacing estimates, whose small unmatched
tails determine $r_{\rm cap}$, came solely from the
unchanged two-leg calculation. They require no factor
growing with $K$. The [remaining payments](ORDER.md#complete-local-price-accounting)
now apply term by term. Choose the lower tails and local
gate changes sufficiently small by increasing $M$ at
fixed spin parameters, then the high errors at the same
precision by the four choices above. Incomplete colour
classes at cuts admit the same spare-colour extension for
the larger finite range. This proves the order assertion.

For the stronger comparison retain the complete spin term
on matching junctions. There is zero record error. All
additional long payments vanish on perfect blocks, and
a neighbourhood with no tests is perfect after a fixed
trim. Thus the uncovered sites still cost $c\omega$ each
and all unconditional errors can be bounded by $C\omega\xi$
per centre. Local changes of the circuit can simultaneously
be made at most $C\xi$. This gives precisely the full-space
inequality and perfect compression of (12). The record,
joining, entropy and spectral-subspace arguments use only
these comparisons, the small gates, the translation
symmetry of the physical Hamiltonian and the stated spin
references. This proves the second part. For the third,
the projection of a physical bond and its cut costs are
identical under these same bounds. The finite-contact
operator $D_\kappa$ in the perturbation proof vanishes.
The spin perturbation estimates there therefore give the
claimed specialization.

Codex (GPT-6), 2026-12-19. Analytic proof, no independent review.
The [uniform polynomial schedules](UNIFORM_POWERS.md)
give explicit simultaneous choices, including a version
with a correction to the existing WW price.
