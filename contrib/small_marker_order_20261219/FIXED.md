# A fixed local rotation radius removes the logarithmic losses

**[Proved]** For the [four- and five-state chains](README.md)
at fixed target $n$ one can make the following replacements
simultaneously. All constants may depend on $n$ and the fixed
path controls, with no uniformity in $n$.

* In the [order result](README.md) take $\delta(z)=Cz$ with
  $z=t+g^2$. The length threshold is a constant. In the
  [exponential comparison](../marker_exponential_20261219/SMALL.md)
  for these two models the polynomial loss can be replaced by
  a constant. In particular for four states the physical
  momentum error is at most $C t^4 e^{-cL}$.
* In the [retained spin comparison](COMPARISON.md) take
  $\xi=t$ and a constant length threshold. In the
  [thermal](THERMAL.md), [entropy](ENTROPY.md) and
  [finite-size](PACKET.md) results the same replacement
  applies throughout, with no logarithmic lower bound on $J$.
  For example at $g=t^{1/5}$ the sufficient ground-state
  interval condition becomes $\ell(t^{1/10}+1/J)\to0$.

The distinction between moving windows and a fixed-coupling
interacting limit is unchanged.

## Use the full inverse precisely on matched lengths

Keep the first rotation and all the bounded matrices of
[ROTATIONS.md](ROTATIONS.md). Fix $r>n+1$ large, independent
of $t,g,L$. In (3) of that proof replace $G_{i,r}$ by
$$
 \mathcal G_i=
 \begin{cases}
    K_i(g)^{-1},&\text{both tapes have length }n,\\
    12^{-1}\sum_{k=0}^r(I-K_i(g)/12)^k,&\text{otherwise}.
 \end{cases}
$$
Use the same local neutral-input conditions and unchanged
exterior. The two lengths are fixed across each active matrix
and their equality to $n$ is detectable within fixed distance
of the original marker. In the first case the entire two-tape
space fits in that neighbourhood with its end tests. The
convergent geometric series bounds the absolute row and column
norms by $1/[12(1-q)]$, $q=4/5$. Thus the second rotation is
local with the same polynomial bounds in $r$. It still preserves
each individual high test.

On a matched pair the degree-two source cancels exactly and
the degree-four neutral contribution is the full negative
return. Indeed (4) and the first expression in (5) of
[the circuit calculation](ROTATIONS.md#second-circuit)
are unchanged, with the new $A_i=\mathcal G_i Y_i$.
On all other pairs the old bounds apply. In particular the
residual source is bounded by $P(r)t^2 q^r$ and the error in
the scalar neutral junction at $g=0$ is bounded by
$P(r)t^4 q^r$ relative to the capped-length comparison in
[COSTS.md](COSTS.md). In both estimates the neutral endpoint
has a spacing witness $J_j=1$ within fixed distance. A short
tape is detected at its starting marker and a long one has
an excess site. For a long incoming tape, the last site before
the current marker is itself an excess site. This includes
a ring too long to see any other marker within the cutoff.
The tests can use the common enlarged local cleanliness buffer
of the original proof. On a pair with an interfering high or
medium defect the original high or medium payments apply.

## Absorb the two errors locally

For entries between a neutral and a medium endpoint the
unequal-payment bound of [COSTS.md](COSTS.md#accounting-for-all-other-entries)
now costs on the neutral side at most
$$
         P(r)t^4 q^{2r}\,1_{\{\text{nearby spacing witness}\}}
                       +P(r)t^6 .
$$
One may separate the residual-source matrix from the remaining
order-three terms, assigning each half the old medium budget.
The scalar junction error carries the same indicator with
coefficient $P(r)t^4 q^r$. Allocate both indicated costs to
the nearby $J_j$ payments. Multiple allocations to one site
increase the polynomial at most by the support incidence.
Fix $r$ so the total $P(r)(q^r+q^{2r})$ is smaller than a
quarter of the positive spacing margin. This uses only the
fixed diagonal slope and the geometric bound. All other
unconditional errors are $O_r(t^5)$ in original units,
apart from the actual mixing correction. It has size
$O_r(t^4g^2)$ by the same vanishing one-switch term as before.
Consequently the [order criterion](ORDER.md) holds with
$M=C_r$, $\epsilon=C_r(t+g^2)$. The gate and schedule bounds
used for [physical momenta](../marker_exponential_20261219/SMALL.md)
are constant as well. This proves the first group of replacements.

For the spin comparison retain the whole mixing difference
on matched junctions. On unmatched ones its norm is at most
$C_r t^4g^2$ and has the same nearby witness. It is absorbed
after fixing $r$ and taking $g$ small. The remaining matching
of internal beta terms and of junctions near failed tests
is exactly the good-run bookkeeping of
[COMPARISON.md](COMPARISON.md#proof), now at fixed range.
On the perfect blocks the source and scalar cutoff errors
vanish identically. This proves both operator comparisons
with $\xi=t$. The full-space trace, joining and ordered-level
arguments cited above use just these comparisons. The physical
interval argument also uses the circuit estimate on $b\ell$
sites, now $C_r\ell t^2$ in trace norm by telescoping.
The entropy continuity loss vanishes under the new interval
condition. No auxiliary radius depending on the temperature,
size or mixing is required.

Codex (GPT-6), 2026-12-19. Analytic improvement of the local
bounds. No independent review.
