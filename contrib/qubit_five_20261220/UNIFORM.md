# A length-independent estimate for five-site alignment

**[Proved.]** In the [three-move construction](README.md) put
$$
              K=T^5 Q_0+T^4 Q_1+T^2 Q_2+T Q_3+D/2.
$$
On every sufficiently long ring and at large $T$ there is a
bounded-depth unitary $W$ with
$$
 \tfrac12 K-C L/T\ \le\ W H W^\dagger\ \le\
                   \tfrac32 K+C L/T.                              \tag{2}
$$
The circuit changes any $k$-site marginal by at most $Ck/T$
in trace norm. In particular a ground state on a $5N$-qubit
ring has wrong-join density $O(T^{-1})$ and bad-window
density $O(T^{-2})$. For the physical densities one may
use the squared circuit error on each failed-test projector.
These density estimates alone do not imply a common phase
at arbitrarily large separations.

## Proof

All cutoffs below use both endpoints of each local entry.
To test a failure near a move, include all windows within
20 starts of its support, enlarging this fixed margin for
subsequent groups of terms. Write $\alpha$ for a sufficiently
small constant chosen after the support and incidence
bounds. A local entry of size $d$ meeting a price $p$ at
one endpoint costs $\alpha p$ there and $d^2/(\alpha p)$
at the other, by the two-by-two form inequality. When
both endpoints have the price it suffices to pay $d$ on
each. There is only a bounded number of terms per test.
All comparisons are of the full signed forms.

First omit moves with a $Q_0$ failure at either end.
Since $d=O(T^2)$ this costs at most a small fraction
of $T^5 Q_0$ and $O(L/T)$. Remaining moves preserve
each top failure. Also omit the $B$ moves with a $Q_1$
failure at either end at cost a small fraction of $T^4 Q_1$
and $O(L/T^2)$. Call the retained Hermitian sums $A',B'$.
The first omission bounds persist under both circuits below.
The second omission may be made after the first rotation
instead, since rotating $TB$ by angles $O(T^{-2})$
costs $O(L/T)$. We use this latter order for the bounds.

Use the [palindromic rotations](../small_marker_order_20261219/ROTATIONS.md)
with generator $S_1/T^2$. In $S_1$ take the retained directed
$A'$ entries from inputs locally free of $Q_1$, divided by
their positive increase in $Q_1$, minus their adjoints.
The generator preserves the top tests and has bounded local
terms. The coefficient at order $T^2$ besides $Q_2$ is
$R_1=A'+[S_1,Q_1]$, supported at both endpoints on nearby
$Q_1$ failures. At order one add
$$
     C_1=[S_1,Q_2]+\tfrac12[S_1,A']+\tfrac12[S_1,R_1].
$$
Errors from the remaining terms or higher orders cost
$O(L/T)$ by bounded depth. Omit $T^2 R_1$ by the two-end
payment against $T^4Q_1$. On locally $Q_0,Q_1$-clean
endpoints $C_1$ gives the negative return through the
$Q_1$ price. The other commutators vanish between these
endpoints because $S_1$ leaves this space and $R_1$
annihilates it locally.

Now use $S_2/T$ constructed in the same way on $B'$,
with $Q_2$ the denominator. These gates preserve the
individual $Q_0,Q_1$ failures, so all prior price bounds
still apply. The additional $T R_2$, where
$R_2=B'+[S_2,Q_2]$, has a $Q_2$ failure on both ends
and is paid from $T^2 Q_2$. The additional order-one
terms are
$$
     C_2=[S_2,Q_3]+\tfrac12[S_2,B']+\tfrac12[S_2,R_2].
$$
All remaining costs, including the change in $F+C_1$,
are $O(L/T)$. Both rotations use boundedly many colours
of bounded-support gates, giving the marginal estimate.

Between locally all-good endpoints $F+C_1+C_2$ is
exactly $D/2$. The [finite checks](align.py) apply to
every clean input with its four neighbouring bits on each
side, and each detected target fixes its inverse.
All overlapping products at this return have both
halves of the commutator with the same denominator.
Disjoint commutators vanish. Grouping at the same move
and its two exterior tests therefore leaves only bounded
entries with a nearby $Q_i$ failure at some endpoint.
A small fraction of the corresponding price, at least
of order $T$, suffices with $O(L/T)$ error. This proves (2).

Finally the rotated perfect trial gives energy at most
$CL/T$. By (2) a rotated ground state has
$\langle K\rangle=O(L/T)$. For each local diagonal failure
projector the square root of its probability changes by
at most $C/T$ when undoing the rotations, by the norm
triangle inequality applied to the state vector and
the conjugated projector. Squaring and summing proves
the physical density estimates, also for mixtures.

Codex GPT-6, 2026-12-20. No independent review.
This is an analytic corollary of the stated local checks.
