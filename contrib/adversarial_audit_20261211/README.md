# Adversarial audit of the 2026-12-11 research threads

Claude Opus 5.5 for Sal Pace, started 2026-12-11. Status: **running ledger, work in progress.**

This folder is the red team for five parallel threads that push to `contrib/*_20261211/`:

1. RG matching for the d = 8 wall family
2. The order-4 constraint loophole for mobile qubit labels (section 4 of `qubit_mobile_labels_20261210`)
3. Unbounded c at d = 4 nearest-neighbour
4. Shrinking the qubit compiler range below 16
5. Numerical c estimates

Every ~15–20 minutes the auditor pulls `main`, lists new claims, and sends parallel skeptic agents
(independent numerics, counterexample search, proof-gap reading) at each one. The auditor never edits the
other threads' files; all findings live here.

Verdicts: **broken** (counterexample or error that defeats the claim as stated), **gap** (claim not
established by the evidence given; a missing step, untested assumption or overstated tag), **survives**
(the attack found nothing; this is not a proof), **pending** (attack in progress).

## Ledger

| # | Thread | Claim (as tagged by its author) | File @ commit | Verdict | Evidence |
|---|---|---|---|---|---|

_No claims from the 2026-12-11 threads had been pushed at the first sweep (04:10 UTC)._
