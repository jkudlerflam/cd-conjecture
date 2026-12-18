# Ten-letter finite-cell matching, including the physical trace

**[Proved]** The answer to [issue 2](https://github.com/jkudlerflam/cd-conjecture/issues/2)
is **yes at sufficiently small fixed coupling**. This is an additional
review and a direct proof of the previously imported action estimate
for this cell. The result is uniform in the number of cells and
does not divide by the logical bandwidth. It does not prove the XXZ
infrared assertion, a thermal central charge, or the mobile wrapper
estimate.

## Scope and results

Use the one-site translation-invariant Hermitian nearest-neighbour
[ten-letter demonstrator](../routeA_demonstrator/cell.py) with
$D_0=D_1=1,\ \kappa_{\rm pair}=3/5,\ J_p=2,\ J_z=-1,\ \mu=11/20,\ K=2$.
Fix the conserved period-three $PBP$ translate on $3M$ sites,
$M\ge3$, and take the port multiplier $\lambda$ in
[CELL (2)](CELL.md). These are exactly the sufficient inequalities of
[C47 (27)](../../codex/work_C47/PROOF.md).
The conclusions concern integrating the massive modes of this
sector. [All-pattern selection](../demonstrator_selector_20261218/README.md)
is a separate input. The benchmark couplings $0.05,0.10,0.15$ are
outside the certified matching range.

* **[Cell and SW audit](CELL.md).** The two-dimensional code, gap
  $2/5$, grading, charge, conjugation, local reduction and coefficient
  slack hold in the actual 32-state cell after the existing finite
  Schrieffer–Wolff rotation. The symmetric embedding has 60 massive
  modes, gap $1/5$, and every embedded state has even auxiliary parity
  separately at each cell. Only the logical parity selects the spatial
  twist. The published [Pedra–Salmhofer Theorem 4.5](https://www.wias-berlin.de/people/koenig/www/FG/PedraSalm.pdf#page=18)
  has the field loss used by the repository.
* **[Direct connected expansion](TREES.md).** At all $\beta>0$ the
  enlarged action changes by at most $4r_\lambda$ on adding the
  remainder, in the [specified matching norm](../direct_attack_20261028/infrared/FINITE_CELL_MATCHING.md),
  $r_\lambda=C_{768}|\lambda|^3$. The scalar density is controlled as
  well. After extracting the instantaneous compression of the remainder,
  the remaining zero-temperature correction has norm $O(r_\lambda^2)$.
  A single off-diagonal event cannot close a vacuum excursion.
  The whole action at finite inverse temperature differs from its
  periodized infinite-time version by $O(e^{-\beta/80})$. These
  estimates use labelled spanning trees and a thermal trace bound for
  all residual Wick minors.
* **[Exact restriction](VALID.md).** A sum over deleted interaction
  supports removes the unused Fock states before the final logical
  trace. For $\beta\ge1000$ it changes the enlarged action by
  $O(e^{-0.08\beta})$ in the desired spatial and time weights,
  including the scalar density. Thus the large-$\beta$ matching
  statements hold for the physical frozen-sector trace with the
  appropriate two parity projections. No signed trace is used as a
  normalization.

In particular the logical action in the limit of infinite time is
the second-order XXZ interaction ($\Delta_{\rm XXZ}=27/182$) plus
an instantaneous $O(|\lambda|^3)$ correction and an
$O(|\lambda|^6)$ possibly time-dependent correction. The latter orders
are in physical time units. Both preserve charge, translation and
conjugation, with conjugation relating twists when necessary.
The ratio of the total action error to the hopping
$9\lambda^2/32$ tends to zero as $\lambda\to0$.
A proof of infrared stability for that logical action would be an
additional result.

## Reproduction and checks

Run `python3 -B check.py` with NumPy here (seconds on one CPU).

* **[Exact arithmetic]** $0<|\lambda|\le2^{-12000}$ satisfies the
  sufficient conditions. To reproduce the conservative bounds, use
  $e<\sqrt8$, hence $v\le6\cdot 2^{2304}$ and
  $a_A\le(16/5)2^{1152}$. The script verifies $C_{768}<2^{11560}$
  and $4r_\lambda/(9\lambda^2/32)<2^{-435}$ at the endpoint.
  The tests extend downwards by monotonicity. These huge exponents
  reflect a coefficient majorant, with no assertion of sharpness.
  The Prüfer sum is checked by enumeration through seven vertices.
* **[Numerical]** The simultaneous charge eigenbasis gives 15 excited
  doublets and gap $0.4$. The full 1,024-dimensional two-cell inverse
  applied to the physical source reproduces the rational XXZ matrix
  to $9\,10^{-16}$. The validity identity is tested separately in
  a small, noncommuting three-cell model with two auxiliary modes per
  cell, in both logical parities at four temperatures. Relative
  discrepancy was below $3\,10^{-14}$.

Derived and tested by OpenAI Codex (GPT-6), December 18, 2026, in
a separate pass from the existing C47 notes. The new checks are by
the same model as this write-up. Independent human review is pending.
