# A common strip prediction at two lengths

**[Certified infimum brackets on finite arrays.]** Use the
[phase-1.53 qubit](README.md), with the even 128-site and
odd 256-site open states of [the contraction audit](PHASE256.md).
Keep the [independent reflected pairs](FOLDED.md) and require the
same probe overlaps and physical speeds at both lengths. Allow
arbitrarily many pairs. This tests the leading strip prediction
without size or parity corrections. Set aside flux as in
[the two-channel analysis](TWO256.md).

For each state use the nine long-range covariances $C$,
the eighteen shorter [endpoint to middle covariances](ARMS.md)
$A$ and the 27 energy vertices $H$. Divide each residual by the
raw Frobenius norm of its own **whole list at that length** and
take RMS across the indicated lists and both lengths.

| Lists | Reciprocal pairs | Arbitrary positive speeds |
|---|---|---|
| $C$ | .0327205–.0327207 | .0253367–.0253435 |
| $A$ | .0292713–.0292715 | .0228573–.0228579 |
| $H$ | .0516672–.0516674 | .0284399–.0284547 |
| $C,A$ | .0372893–.0372895 | .0317500–.0317570 |
| $C,H$ | .0432442–.0432444 | .0269330–.0269441 |
| $C,A,H$ | .0426242–.0426245 | .0306863–.0306957 |

Thus 3% is feasible for the longer covariances and energy together
with unequal speeds. Even the full speed class misses that threshold
when both distances are included. This is a deterministic comparison
on the saved arrays. There is no statistical interpretation of 3%,
and finite-size effects or a change of sector can affect this test.

## Certificate

For each unit-speed kernel in [the continuum bound](ALL.md) stack
the predictions at the two lengths *before* optimizing. Scale both
the target and the kernel rows by the same factors used in the loss.
In the covariance problem also concatenate the two distances where
indicated. One rank-one overlap matrix at a given speed ratio then
produces the entire stacked column. Allowing sums gives exactly the
same positive semidefinite constraint on that matrix as for a single
state. The same compactification and entrywise kernel remainder work
in every row. In particular the slow-branch column rescaling for $H$
depends only on speed ratio, hence is common to both states.

For the joint infimum, covariance and energy may be optimized
separately. At fixed ratio a common speed multiplier $m$ leaves
both covariances unchanged and multiplies energy by $m$ at *both*
lengths. Take $m\to0$ on covariance generators and $m\to\infty$
with overlaps divided by $\sqrt m$ on energy generators. This gives
the reverse inequality in closure, first with finitely many interior
ratios and then by approximation. There is no such separation between
$C$ and $A$. The combined squared error therefore has weights $2/3$
on the joint $C,A$ squared error and $1/3$ on $H$ in the last row.

[Run the interval check](shared_fold.py) from this directory with
the dependencies of [the single-state calculation](ALL.md).

    OPENBLAS_NUM_THREADS=1 python3 shared_fold.py

[Output](shared_fold.txt). Group indices 0, 1, 2 stand for $C,A,H$.
The combined lines use 0 for $C$ and 3 for the joint $C,A$ group.

Codex GPT-6, 2026-12-19. No independent review.
