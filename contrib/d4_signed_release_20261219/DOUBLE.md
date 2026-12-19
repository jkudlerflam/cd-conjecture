# The two-carrier correction and a delay through fifth order

**[Proved.]** Take the [signed one-sided release](README.md)
on either selector, with fixed-ring high limits first, $n\ge1$
and $L=(n+6)J$, $J\ge3$. There is a schedule with both reads
nonzero at positive release strength on which **all terms
through fifth order are scalar on the selected tapes**.

Specifically keep $w,m,\delta$ and all upper terms unchanged,
set $h=l=\epsilon\delta$ and use the old
[spacing price](../d4_long_marker_20261219/SPACING.md#a-price-and-its-window)
computed at $h=l=0$. In particular $z=m+\delta$ as before.
The proof works with $h=\epsilon h_1$, $l=\epsilon l_1$
for arbitrary fixed real $h_1,l_1$. Both may also be set
identically zero, saving all four stationary read pairs.
The tied selector then uses nine reversible pairs. The
signed hop (1) remains. These changes introduce no new
scale. Spacing selection is the same unrestricted comparison
with the new price, since the stationary reads annihilate
every zero layout and the second-order inverse is evaluated
at zero read.

## Organizing the excursions

All moves conserve the number of carrier letters. Delete
those letters and label the remaining bit positions in order.
A run occupies a cut between bits. In these coordinates a
long run is an immobile stack of A's. A singleton crosses
an empty neighbouring cut by moving through the intervening
bit, flipping it for A and leaving it unchanged for B.
A release from a stack moves its rightmost A one cut right,
making a B across the mandatory bit 1. Its inverse joins
that B to the right end of the stack. The reverse move across
bit 0 cannot join by the guard test. While a stack has at
least two carriers, the gap to its right is therefore
independent of the one to its left. In physical coordinates
its leftmost site stays fixed. The rules include the
constraint on neighbouring occupied cuts from $A0A,B0A,A0B$.

Use a Schur complement on the zero layouts of the compressed
unperturbed Hamiltonian. On the complement the fixed-ring
inverse has a gap and an ordinary Taylor expansion for spectral
parameters $E=O_L(\epsilon^2)$. At zero reads, non-release
walks preserve all stacks of size at least two, all singleton
species, and their order. Each release or stationary read
changes the parity of the number of B's. Since the price
appears at order two, odd coefficients on zero layouts vanish
for the scaled reads. Equivalently conjugation by $(-1)^{N_B}$
changes $\epsilon$ to $-\epsilon$ and is identity there.

Through four first-order operations, a path between zero
layouts cannot dissolve a stack. Dissolution needs three
releases on that stack and restoration of a four-run needs
three mergers. For this count, after two operations the
only possible new singletons came from releases, with at
most two of them. If both are present they are B's, so
none form a new long run by the unperturbed walk. For a
four-step return the middle state must be accessible from
both ends in at most two operations. Matching the remaining
stacks forces the original layout. One can discard zero
returns in the interior of a Schur path, or treat their
products separately since the lower coefficients are scalar.

## Fourth order

Two first-order operations on each of two gaps give scalar
returns. One may use the heat integral of the inverse on
the double excursion, since the occupied gaps are independent.
In each gap the endpoint heat kernel in B is scalar at all
times by the [single-head inverse](README.md), or directly
by species conservation at zero reads. The same conclusion
holds for terms with a single propagating head, including
internal weak hops, price or spectral-parameter insertions.
In a one-head path the price shifts are scalars for the
whole path. The spectral-parameter derivative of the
second-order term is also scalar.

This leaves two emissions from the **same** four-run.
Write $K_1,K_2$ for the paths with the remaining stack
of size three or two and respectively one or two singletons.
Include the shortened stack price and all singleton prices.
On the selected tape the first path has cuts $1,\ldots,n+1$.
The second has cuts $1\le i<j\le n+1$ with the same $n$
intervening bits and the guard tests. If $j=i+1$ and
the separating bit is zero, only BB is permitted.
Write $U$ for injection into the first cut in B, and $D$
for a second such insertion whenever allowed. Then the
remaining fourth-order operator per tape is
$$
       -W^\dagger K_2^{-1} W,\qquad W=D K_1^{-1}U.             \tag{4}
$$
Indeed both inverse paths stay on their own tape and the
other two weak operations must be the reverse insertions.
For the scaled reads only B and BB occur in these two paths.
Every ordered pair of different cuts is then allowed,
and the ordinary moves copy all bits. Thus (4) is scalar,
proving the fifth-order claim. The order-two spacing gap
persists, with no mixing into different spacings through
these returns.

With **fixed** reads $h=l=\delta$ the same fourth-order
formula applies to the additional two-head channel, with
the stationary reads included in $K_1,K_2$. They can
change the species during a visit. In this case the third
coefficient is already scalar by [the signed calculation](README.md).
At lengths one to six (4) is numerically non-scalar for the
original untied prices. Thus switching the read scale has
a detectable effect.

Run `OPENBLAS_NUM_THREADS=1 python3 double.py` here with
NumPy and SciPy in a few seconds. The [physical-word check](double.py)
computes the two returns at $n=1,\ldots,6$ in both cases.
[Output](double.txt). Codex GPT-6, 2026-12-19.
No independent review.
