# Testing the fitted qubit modes closer to the centre

**[Numerical predictions and certified bounds on fixed arrays.]**
Use the uniform nearest-neighbour [phase-1.53 qubit](README.md)
on the same 128-site open state. There are eighteen more
four-by-four covariance matrices in the contractions that
were unused in [the two-channel fits](TWO128.md) and
[the three-channel fits](PHASE128.md). Keep all the
original parameters including the probe normalizations.
These are new observables on the same state and share
filters with the training measurements. They are not an
independent state or an independent statistical sample.

## Two shorter separations

Let $A$ denote the combined list linking each endpoint
filter to each of the three **site** middle filters
used in flux, with the outer probe first in both lists.
Thus $A$ has nine matrices for the left and nine for
the right. Use the same four probes $n,D_1,K_1,D_2$
also at the middle. In particular the identity omitted
in the outer $n$ cancels by connected subtraction.
Multiply by $-L^2$ as in $C$, the longer-separation list.
For each pair with overlaps $W$ the prediction for the
left list at filter positions $x,y$ is the filtered
$W D(x,y) W^t$ of [the strip model](FOLDED.md), and on
the right use $D(z,y)$. Swapping both speed and overlap
columns leaves each prediction unchanged.

The following are relative Frobenius errors on the
**entire** $A$ list. Unit weighting uses the same
diagonal congruence estimated on $C$ as in training.
Use the fit trained in the corresponding metric.

| Training | Pairs | Speeds | Raw | Unit |
|---|---:|---|---:|---:|
| $C,H,F$ | 1 | free | .36459 | .18417 |
| $C,H,F$ | 2 | one common | .23716 | .17274 |
| $C,H,F$ | 2 | reciprocal | .24620 | .18853 |
| $C,H,F$ | 2 | free | .23188 | .19497 |
| $C,H$ | 2 | reciprocal | .09018 | .08670 |
| $C,H$ | 2 | free | .08098 | .08391 |

At the free two-pair fit without flux the raw errors
separately for anchors at $L/8,3L/16,L/4$ and their
reflections are .05054, .06674, .08862. The error
increases toward the centre, where the separation is
smaller. The relative distance from the required
reflection symmetry of $A$ is just .0000063. The
[failed flux reflection](PHASE128.md) is therefore
quite different from the discrepancies here.

## How much can extra pairs help?

**[Computer-assisted proof under the strip hypotheses.]**
Now allow refitting arbitrary finite multiplicity on
$A$ alone, or on $C,A$ together at equal weight, using
the root mean square of the two relative errors.
These are intervals for the **infima**, inclusive of
the closure, on the stored binary64 arrays.

| Target | Speed restriction | Raw | Unit |
|---|---|---|---|
| $A$ | reciprocal | .0258368–.0258370 | .0259313–.0259315 |
| $A$ | none | .0180396–.0180418 | .0216774–.0216792 |
| $C,A$ | reciprocal | .0338820–.0338822 | .0451276–.0451278 |
| $C,A$ | none | .0262399–.0262555 | .0404965–.0405150 |

At fixed velocity ratio the positive matrix of stacked
overlaps must fit all eighteen added geometries
with the **same** four blocks as for $C$. For reciprocity
use the single kernel at equal speeds. Otherwise apply
[the all-speed certificate](ALL.md#compactifying-both-positive-cones)
to the augmented covariance curve, with no rescaling of
a branch. The same real separation $1/64$ and site bounds
$(1/32,31/32)$ hold on each added link, checked directly
on the filters. The ellipse proof thus applies to every
entry. The verifier checks real kernel order against both
orientations, contracts the filters in balls and certifies
the primal and dual inequalities with 64 Bernstein
coefficients on each part. For the joint target multiply
$A$ and its prediction by $\|C\|/\|A\|$ in the chosen
metric before normalizing the concatenation. The initial
congruence can be absorbed in the unknown overlaps.

For example a one-percent raw fit to these two lists
is impossible even with unrestricted pair count and
speeds. The result does not quantify lattice corrections,
boundary conversion, finite state accuracy or the
infrared Virasoro charge.

## Reproduction and next size

Use the [dependencies](requirements.txt) in this folder,
with the archived tensors already contracted to CSV.
The [prediction check](arms.py) reads both sets of
stored fits. The [bound calculation](arm_bounds.py)
uses only the measurements and kernels. Allow about
20 seconds with one BLAS thread.

    export OPENBLAS_NUM_THREADS=1
    python3 arms.py 128
    python3 arm_bounds.py 128 8

[Predictions](arms128.txt) and [bounds](arm_bounds128.txt).
The last three columns of each prediction row are the
per-anchor errors. Use the identical definitions at
256 when available, including prediction by the
128-site parameters via the second argument of
the prediction script. The comparison across lengths
also changes the selected parity.

Codex GPT-6, 2026-12-19. No independent review.
