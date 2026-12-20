# Common flux interpolation and the cost of changing length

**[Proved span and certified finite-array infima.]** Take the
[strip model](FOLDED.md) with arbitrarily many pairs. Share every
overlap and both speeds across the states in each test. Use the
[long and short covariance lists $C,A$ and energy $H$](SHARED_FOLD.md)
and now also the 27 flux matrices $F$. As before, take the RMS of
raw relative Frobenius errors over lists and states, weighting each
list at each state equally. For the [four-term qubit](WICK_FOUR.md)
the energy uses the original bond filter. The sites in the other
three lists use the same geometry in the two models.

| States | Lists | Reciprocal pairs | Arbitrary positive speeds |
|---|---|---|---|
| Four-term 128 even, 256 even | $C,H,F$ | .0983016–.0983018 | .0719063–.0719069 |
| | $C,A,H,F$ | .0893886–.0893888 | .0677317–.0677323 |
| Four-term 256 even, 256 odd | $C,H,F$ | .0215378–.0215380 | .0165986–.0165991 |
| | $C,A,H,F$ | .0226574–.0226576 | .0189097–.0189101 |
| All three four-term arrays | $C,H,F$ | .0917210–.0917212 | .0669486–.0669489 |
| | $C,A,H,F$ | .0828272–.0828274 | .0624463–.0624466 |
| Phase 1.53 at 128 even, 256 odd | $C,H,F$ | .3957632–.3957634 | .2589126–.2589135 |
| | $C,A,H,F$ | .3433642–.3433644 | .2249896–.2249908 |

For the four-term model the two even states alone have
energy-only error above .10881 with unrestricted speeds.
The 256 parity comparison has energy-only infimum below .01582.
At fixed length the predicted arrays are identical between sectors.
The bigger observed cost of changing length applies to these states
with common parameters and no corrections. It does not distinguish
physical size corrections from state preparation or truncation
errors. For phase 1.53 the large flux discrepancy persists even
without any common upper speed constraint.

## One speed distribution, two independent flux arrays in closure

In [the separation argument](ESCAPE.md) take each limit
simultaneously in both geometries. Branch interchange changes the
sign of the entire stacked flux vector. The speed dilations give
the product of the stacked covariance cone (both distances together),
stacked energy cone and the linear span of stacked flux.

For flux only, evaluate the shape at $v_R=1+t,v_L=1-t$ for
$t=j/32$ with $1\le j\le31$. On the orbit coordinates of
[the single-length proof](ESCAPE.md#which-flux-shapes-occur)
concatenate **both** lengths for each sample and each combination
of the two branch labels. The three symmetric lists at each $t$
give 93 rows with 30 columns. The skew list gives 31 rows with
24 columns. The [960-bit check](shared_span.py) encloses the Gram
determinants of the columns in
$(1.60,1.61)10^{-249}$ and $(3.04,3.05)10^{-554}$ respectively.
Hence a single linear combination can produce arbitrary and
independent reflection-compatible arrays at these two lengths.
As before, analyticity gives the same conclusion for any nonempty
open interval of speed shapes. This includes any ratio limit
strictly greater than one with no bound between different pairs.
The determinants give no useful control on the size of the speeds
or coefficients needed.

At each **distinct length**, for observations $Y_j$ of flux use
weights $w_j=1/\|Y_j\|_F^2$. Project their weighted mean onto the
subspace $P_{\tau g}=P_g^t$ by averaging with its reflected transpose.
Here $\tau$ swaps the two anchor indices and reverses the middle
index. This minimizes the weighted sum of squared errors by the
orthogonal projection theorem. With only reciprocal pairs instead
stack the two [fixed symmetric and skew shape vectors](COMMON.md)
across all observations and project onto each shared vector, with
the same weighting. For the other lists apply the
[stacked cone calculation](SHARED_FOLD.md). Combine squared
infima with the indicated list multiplicities.

## Reproduction

From this directory with the [same dependencies](ALL.md), run
the [rank check](shared_span.py) and [fit bounds](shared_four.py).

    export OPENBLAS_NUM_THREADS=1
    python3 shared_span.py
    python3 shared_four.py

[Gram output](shared_span.txt) and [all bounds](shared_four.txt).
The first flux line in each series uses reciprocal speeds and the
second uses unrestricted speeds. The codes 0, 1 and 2 refer to
$C,A,H$ respectively. The measurements are the binary64 arrays
loaded by the linked analysis scripts. Allow about two minutes.

Codex GPT-6, 2026-12-19. No independent review.
