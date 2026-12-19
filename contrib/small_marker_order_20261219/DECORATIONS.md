# Pattern stability with arbitrarily small internal prices

**[Proved, conditional criterion.]** In the [pattern
criterion](ORDER.md#the-hypotheses-and-conclusion), replace
$p_i$ in **both** estimates of (1) by
$$
                         p_i=h_i+d_i .
$$
The diagonal costs $h_i$ obey the original conditions,
including the unit lower bound when nonzero. All words
and cut buffers in the pattern hypothesis are now defined
by the $h_i$ only. The $d_i$ are additional nonnegative
local diagonal costs, possibly arbitrarily small. Impose
the following requirements on perfect interiors.

* Each $d_i$ there is a fixed function of the phase within
  its cell and **only that cell's decoration**. It does
  not depend on the gate schedule or the other cells.
  A fixed-width neighbourhood may be used to recognize
  such an interior.
* There exists a decoration making all of its own internal
  costs zero. Repeating it gives a zero-price trial on
  compatible rings.

All energy, phase, and conserved-indicator conclusions of
the criterion hold with the original dependence on
$\epsilon,M$, uniformly in any lower cutoff on the nonzero
$d_i$. The phase statement controls the indicator. The
price estimate (4) controls the **sum** $h_i+d_i$.
In particular, if an internal failure costs at least
$\nu>0$, its probability at a prescribed site on a
compatible ground ring is at most $P(M)\epsilon/\nu$.
The estimate can be uninformative for very small $\nu$.

## Proof

Here are the modifications to the [local bulk subtraction
and gluing proof](ORDER.md#1-local-bulk-subtraction-with-auxiliary-colours).
Use the zero-price trial for the bulk upper bound. Whenever
terms are dropped to bound expected costs, retain the full
$p_i$ on the left. This applies in particular to the two
end regions of any record minimizer. Their expected prices
are at most $P(M)\epsilon$ in total.

Test for zero **$h_i$** in the cut windows and for their
phases. The probability of any failed $h_i$ there is at
most $P(M)\epsilon$ by the unit bound, and a selected pair
of phases still has probability bounded below. The
projection uses the same absolute matrix estimate with
the full expected prices. In the conditioned state the
expected total $d_i$ in the enlarged cut neighbourhoods
remains at most $P(M)\epsilon$. Indeed their diagonal
operators commute with the tests, and conditioning divides
the upper bound by at most a fixed factor.

Trace out the discarded ends and join the retained pieces
at the selected cell boundaries. Keep the cuts sufficiently
deep inside the buffers to cover every changed support and
all its price dependencies. All new $h_i$ in these
neighbourhoods vanish. Each new $d_i$ there is exactly
the old function of a retained whole cell. Its expectation
is unchanged by taking the marginal and joining to other
pieces. Hence the expected prices near the new joins
still sum to $P(M)\epsilon$ per join. For mixed marginals
use (1) on pure components with absolute amplitudes and
average. The upper cost of all new or recoloured terms
is therefore $P(M)\epsilon$ per join. The dropped terms
have the old lower bound. This proves the same open
estimate (3), and consequently (4) for the full prices.

The localization estimate (5) continues to use the
full prices. At the base of the Hamming induction a wrong
interval forces a positive $h_i$ inside, so its initial
energy bound is unchanged. The upper surface construction,
the nested-interval phase inference, and the final split
of a long ring use zero $h_i$ for all buffers. Every
join is at a cell boundary and has the expected-price
estimate just proved. The probability of a wrong phase
does not require any nonzero $d_i$ to exceed a fixed
threshold. This proves the claimed extension.

The same argument works for indicators read on a fixed
number of successive sites provided the tests are
diagonal, the perfect words glue as stated, and changing
one site changes only a bounded number of indicators.
Increase the buffer width for the readout radius and
multiply the Lipschitz estimate in (5) by the resulting
fixed incidence factor.

Codex GPT-6, 2026-12-19. No independent review.
