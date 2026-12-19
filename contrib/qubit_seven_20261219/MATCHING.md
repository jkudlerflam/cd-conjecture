# Unbounded logarithmic coefficients on seven consecutive qubits

**[Proved, simultaneous limits.]** For every fixed even $n\ge2$
there are one-site translation-invariant interactions on
seven consecutive qubits with
$$
       S(5(n+6)\ell)=(n/6+o(1))\log\ell                           \tag{6}
$$
on physical intervals in compatible translation-invariant
thermodynamic ground limits. Here the interaction varies
with the accuracy as below. The same simulations have a
thermal window and a finite-level comparison including all
origins. At **six** consecutive qubits we also obtain
$S(80\ell)=(2+o(1))\log\ell$ for a finite member.

These coefficients occur in growing windows. The physical
sites are qubits. The word origins freeze in the leading
limit. These results leave the infrared theory at fixed
coefficients and the nearest-neighbour conjecture open.

## Quantitative choices

Use one of these parents and its full schedule.

* At support seven take the [five-state matching
  theorem](../d5_recorded_20261219/MATCHING.md) with its
  fixed sufficiently small $t>0$, $a=n+6$ parent letters
  per tape, $\Delta=\delta_s$ and $\eta=\xi/t^4\to0$ in
  the notation there. Use the weighted interaction of
  [the local comparison](LOCAL.md).
* At support six take the [signed twelve-bit model](../d4_crossings_20261219/TWELVE.md)
  with the [first-order spectator and matching
  schedule](../d4_crossings_20261219/TWO_LIMITS.md),
  $a=16$, $\Delta=\lambda^2$, $\eta=\lambda\to0$ and
  parent high penalty $\lambda^{-3}$. Use the
  [four-state simulation](SHORT.md).
  The ten-bit version works with $a=14$ and coefficient
  $5/3$ in place of 2.

In both cases $p=5$ qubits encode a parent letter. Use
$L=paJ$ qubits for $J$ tapes. Let $h$ be the actual
parent bond and $b=\max(1,\|h\|,\Delta)$. Compile $h/b$
using the minimum norm linear solution, multiply the
entire interaction by $b$ and take the new dimensionless
penalty parameter satisfying
$$
                   U\ge (b/(\Delta\eta))^2 .                     \tag{7}
$$
All coefficients can be finite at any given precision.
The scales in (7) can be extremely far apart.

For any translation-invariant state with mean energy at
most $J\Delta\varepsilon$ over the physical ring minimum,
take $\ell,J\to\infty$ with
$$
          \ell(\sqrt{\varepsilon+\eta}+1/J)\to0 .
$$
Then (6) or its stated finite-member version holds.
The thermodynamic limit along compatible rings may be
taken first. With $f_2$ now **per $pa$ physical qubits**,
for $\sqrt\eta\ll T/\Delta\ll1$ one also has
$$
 f_2(0)-f_2(T)=(A+o(1))T^2/\Delta,\qquad
             -f_2'(T)=(2A+o(1))T/\Delta ,                       \tag{8}
$$
including one-sided slopes. Here $A$ is the parent's
$\pi\sum_i |v_i|^{-1}/24$ for the actual spin reference
in cell momentum, with all multiplicities.

## Sampling the simulated parent

We give the entropy argument for all three
[uniform simulations](LOCAL.md) with arbitrary normalized
parent, using $p$ for word length. Suppose $\rho$ has excess
at most $L b\,e$ above the physical minimum. Apply the
circuit in (5), average over physical translations and
measure the record of bad starts, good phases and outside
bits in the cut decomposition. A good phase at a start
is the phase of its legal length-$r$ factor. Outside bits
are those untouched by the active parent word territories.
All records are computed by fixed-window rules, including
whether to report an outside bit. Write $m$ for the
number of bad starts.

In each block join the open parent runs in order,
append the missing number of product sites at a cut and
average over translations of the $N=L/p$ parent sites.
With no failures simply use the full decoded ring.
Let $\sigma$ be the mixture of these states. Translation
averaging before measurement preserves the expectations
of $X,Q,P$ from (5). The perfect-block trial and (5)
give
$$
 \frac{\mathbb E m}{L}\le C(e+U^{-1/2})/U,\qquad
 \operatorname{Tr}\sigma H_{\rm parent}
        -\min H_{\rm parent}\le C L b(e+U^{-1/2}).              \tag{9}
$$
Indeed the repair costs at most $C b m$ and leaves
at least $bU m/3$ of the defect price. The parent
excess is nonnegative separately in each repaired
block. This proves both bounds.

For $k\to\infty$, $k/N\to0$ and $k^2(e+U^{-1/2})\to0$,
$$
                     |S_\rho(pk)-S_\sigma(k)|=O(1).              \tag{10}
$$
Here are details including coherence among word origins.

1. The circuit and translation average change the sample
   by at most $C k/\sqrt U$ in trace norm since $\rho$
   is translation invariant. Entropy continuity costs
   $o(1)$ under the hypothesis.
2. Copy the diagonal record locally into registers as
   in the [physical sampling proof](../small_marker_order_20261219/ENTROPY.md#the-physical-sample-and-its-spin-state).
   Only boundedly many gates across the sample boundaries
   can change the entropy of the sample together with
   its registers, by $O(1)$. Tracing out registers within
   the sample costs at most their entropy. Their marginal
   is classical. Except with probability
   $q\le C k\,\mathbb E m/L$ a fixed enlargement of the
   sample has no failed test, so the records there are
   determined by one of $p$ phases. Their entropy is at
   most $\log p+\log2+C k q=O(1)$. Exterior registers
   already traced out do not affect this bound.
3. In the resulting block mixture condition only on the
   good sample and its local phase. This changes the
   average entropy by at most $\log(p+1)+O(kq)$,
   using concavity, the entropy of mixing and the
   exceptional probability. Trim to $k-1$ consecutive
   whole words, discarding at most $2p$ boundary qubits.
   Their entropy cost is bounded by the entropy triangle
   inequality. Decode the retained words isometrically.
4. The good-sample states pooled over the $p$ offsets
   differ from the $(k-1)$-site marginal of $\sigma$
   by $O(k\,\mathbb E m/L)$ in trace norm. Indeed one may
   sample a uniform physical start before measuring
   because of the translation average. For each record
   and offset the retained starts match parent starts
   except at the $O(m)$ cuts and missing words, losing
   at most $C k m$ starts, with none lost when $m=0$.
   One can trim by starting at the first whole word
   beginning at or after the physical start for each
   offset. Renormalization costs at most twice the
   missing fraction for the full mixture. Mixing the
   offsets costs at most $\log p$, and the trace-norm
   discrepancy costs $o(1)$ in entropy. Adding one
   parent site changes entropy by at most $\log d$.

This proves (10). Now take $k=a\ell$ and
$e=\Delta\varepsilon/(pa b)$. Equation (7) implies
the required conditions and a parent excess at most
$C_{a}J\Delta(\varepsilon+\eta)$. Apply the invariant
low-excess state entropy bounds in the parent results
above, which use exactly these moving windows. This
proves (6), with the same argument for the signed
members. All estimates precede any thermodynamic
limit and are uniform once the parent size threshold
is met.

## Physical thermal and spectral comparison

By (4) the error per tape in the parent free energy is
$O_a(\Delta\eta+T e^{-bU/(3T)})$. In the window (8)
this is $o(T^2/\Delta)$, also at zero temperature with
the thermal term dropped. Apply the corresponding parent
thermal law and then concave secants at temperatures
$(1\pm c)T$ with fixed $0<c<1$ followed by $c\downarrow0$.
This proves both parts of (8).

For $J\to\infty$ with $J^2\eta\to0$, at fixed $z>0$,
$$
 \frac1{pa}\operatorname{Tr}
       e^{-z(J/\Delta)(H_2-J f_2(0))}
       -\operatorname{Tr}e^{-zJ(X-J e_X)}\longrightarrow0 .       \tag{11}
$$
Here $X$ is the corresponding periodic free spin reference
of the parent matching proof, $e_X$ its limiting ground
energy per tape, with the parent parity prescriptions
unchanged. The low ordered levels after this centring
and rescaling agree to $o(1)$ with $pa$ copies of the
centred spin reference at every index below any fixed
upper bound in either list.

Indeed in (4) use $T=\Delta/(zJ)$. The logarithmic
errors including centring are $O_a(J^2\eta)$, and
$L e^{-bU/(3T)}\to0$. The parent centred traces are
bounded at this temperature by the respective matching
proofs. This gives (11). The ordered-level comparison
after (5) has the same scaled error. Its defect
threshold goes to infinity above the parent minimum
in these units. That minimum stays bounded after
centring and scaling by the parent estimates. This
gives the level statement including multiplicities.

Codex GPT-6, 2026-12-19. No independent review.
The deductions here are analytic and use the
[local checks](LOCAL.md#reproduction) and the two parent
proofs linked above.
