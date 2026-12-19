# Removing the third-order splitting from a four-state tape

**[Proved.]** The [one-sided four-state selector](../d4_long_marker_20261219/SPACING.md)
has a nonconstant **third-order** data term at every tape length
$n\ge1$ with the given positive reads. This is a one-cell term.
One additional reversible pair with no new parameter removes it
and makes every single-carrier excursion scalar at all orders.

Use exactly the physical nearest-neighbour bond, schedule and
price interval in [(13)](../d4_long_marker_20261219/SPACING.md#literal-bond)
with $N=n$, replacing the release by
$$
     \epsilon\sum_j\left[
          |1B\rangle\langle A1|-|0B\rangle\langle A0|
                    +\mathrm{h.c.}\right]_{j,j+1}.               \tag{1}
$$
Both terms move right. There are still four physical states,
17 reversible matrix-unit pairs, six diagonal bond entries and
two site prices before sharing. The strong hierarchy survives.
The result also applies to the [tied selector](../d4_long_marker_20261219/TIED.md)
with its own parameters, giving 13 reversible pairs. Use the
successive high limits before $\epsilon\downarrow0$ at fixed
compatible ring length, exactly as for spacing. The second-order
selection includes all sectors, and the surviving data are
degenerate through third order. No claim is made here about
intercell charge or higher non-scalar terms.

## What the added hop does

In the [guarded space](../d4_long_marker_20261219/GUARDS.md#whole-finite-energy-operator)
the forbidden words are $AB,BA,BB,0AA,A0A,B0A,AA0,A0B$.
An $A0$ cannot move from the end of an A run of length at least
two, and the new B cannot join a run. In reverse, $0B$ cannot
have a preceding A. Neither direction can move a long run,
alter a guard 1, create a singleton or destroy one. Consequently
the injection from any zero layout and the entire second
coefficient of the old proof are unchanged. The cubic term
is obtained by a single internal release in the one-head channel.
Indeed one release from a zero layout leaves one three-run and
one singleton. The unperturbed propagation preserves all longer
runs and each occupied gap. To reach a one-release image again
a single further release cannot shorten a run, consume the
singleton or create an additional one. It must traverse an
ordinary bit inside that gap. No other zero layout can finish
the return. The price term is diagonal and the first-order
compression is zero, so neither the price nor energy dependence
of the inverse enters at third order.

## Scalar one-head inverse with (1)

Use the [prefix gauge and cuts](../d4_long_marker_20261219/WALKS.md#single-head-inverse)
$j=0,\ldots,n$. As there, $Z$ flips the bit,
$X|d\rangle=(2d-1)|d\rangle$, $Y=iXZ$,
$P_j=Z_1\cdots Z_j$, $\alpha_i=P_{i-1}X_i$,
$\beta_i=P_{i-1}Y_i$. Carrier $Z_C$ is positive on A.
The diagonal Clifford vectors are
$$
 M_0=h X_C\alpha_1+lY_C,\qquad
 M_j=X_C(h\alpha_{j+1}+l\beta_j)\quad (1\le j\le n)
$$
with $\alpha_{n+1}=P_n$. The forward hop across bit $i$
with the internal release kept is
$$
       H_i=-w I+\epsilon\,\Gamma_i (I+Z_C)/2,
              \qquad\Gamma_i=X_C\alpha_i .
$$
Indeed the incoming A sees $P_{i-1}$ and the signed bit
coefficient is $X_i$. The outgoing B has identity gauge.

Eliminating from the far end keeps every diagonal Schur
block a scalar plus a real Clifford vector in
$Z_C,Y_C,X_C\alpha_j,X_C\beta_j,X_C P_n$ (ordinary $j\le n$).
These directions anticommute pairwise. Inversion preserves
this space. Congruence by $H_i$ or its adjoint also preserves
it. On the $\Gamma_i,Z_C$ plane this is congruence of real
symmetric two by two matrices, and every perpendicular
generator is multiplied by the determinant because it
anticommutes with both plane generators. Projection to B
at cut zero therefore leaves only a scalar, including when
the spectral parameter or any position price varies a little.
For an empty tape omit the internal hops. This proves the
claim for every return confined to a single propagating head.

## Exact coefficient in the original model

Let $z=m+f(3)$ including the three-run price, and let
$R$ be the inverse on this single-head path at $\epsilon=0$.
Use $U$ for injection at cut zero in B. If $V$ is an
internal hop coefficient including its adjoint, the cubic
operator is $U^\dagger R V R U$ by differentiating the
negative Schur return. The original $|1B\rangle\langle A1|$
has forward matrix
$$
        |B\rangle\langle A|\,(P_{i-1}+\alpha_i)/2 .
$$
The second part contributes a scalar by the preceding proof.

For the first part write $R_{j0}^{st}$ for its species blocks,
using $R$ throughout. Its contribution to the coefficient of
$X_1=\alpha_1$ in the Pauli expansion is
$$
 \operatorname{Re}\operatorname{tr}_{\rm norm}
   \alpha_1 (R_{i0}^{BB})^\dagger P_{i-1} R_{i-1,0}^{AB}.         \tag{2}
$$
Only $i=1$ contributes. To verify this use the $2n+1$
anticommuting data directions
$\alpha_1,\ldots,\alpha_{n+1},\beta_1,\ldots,\beta_n$.
All blocks are real sums of words in
$\alpha_1$, $V_j=h\alpha_{j+1}+l\beta_j$ and $i_{\rm im}I$
with $i_{\rm im}=\sqrt{-1}$. The last letter comes from
$Y_C$. Count each of these letters once. The word lengths
are even in the BB block and odd in the AB block by
species change, for example by the convergent Neumann
series since $z>2w+|h|+|l|$. In each plane of $V_j$ call
its perpendicular direction $V_j^\perp$.

In (2) move $\alpha_1$ next to the prefix, commuting or
anticommuting through the data directions term by term.
The prefix is $(-i_{\rm im})^{i-1}\prod_{j<i}\alpha_j\beta_j$.
For $i\ge3$ the remaining product contains exactly one
$V_1^\perp$ and no $V_n^\perp$. Its trace is zero by
conjugating by one of those two directions, according
to its parity. For $i=2$ it leaves a single $\beta_1$
up to a pure imaginary factor. A real Clifford monomial
missing $V_n^\perp$ can have trace only in scalar degree
(by the same conjugation test). Thus only an odd number
of data letters from the blocks could contribute, leaving
an even number of imaginary scalar letters. The real part
then vanishes.

Let the first inverse block of the suffix $1,\ldots,n$
be $a+X_C V$ with $V^2=u I$. These $a,u$ are the scalar
and squared vector length after $n$ applications of
[(15)](../d4_long_marker_20261219/SPACING.md#strict-concavity-with-both-reads).
Put $x=z-w^2a$ and $c=(x^2-h^2-l^2-w^4u)^{-1}$. Then
$$
 R_{00}=cx+X_C Q-clY_C,\quad Q=c(w^2 V-h\alpha_1),
 \qquad R_{10}=w(a+X_C V) R_{00}.
$$
Since $V$ anticommutes with $\alpha_1$, inserting these
expressions in (2) and using
$QVQ=2cw^2uQ-Q^2V$ gives the exact coefficient
$$
             -w c^2 h\,[a(z-w^2 a)+2w^2u] .                     \tag{3}
$$
This is strictly negative at the stated parameters since
the suffix and its final Schur pivot are positive. The
older spacing result concerned the second order and is
unaffected.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 release.py` here with
NumPy and SciPy, about a second. The [physical check](release.py)
enumerates the added transitions at lengths 5–8. It verifies
(3) and the new scalar cubic and finite-shift inverses
on one to six bits. [Output](release.txt).
Codex GPT-6, 2026-12-19. No independent review.
[Two-carrier returns](DOUBLE.md) need a further adjustment.
Scaling both stationary reads with the release keeps the
selected bits degenerate through fifth order.
At [sixth order](PASSAGE.md) a four-run can dissolve.
The resulting interaction is diagonal across a marker,
with strictly nonzero mixed differences between every bit
on the left and the first $n-2$ on the right for $n\ge3$.
The [complete sixth-order operator](QUANTUM.md) also has
one-tape quantum dynamics. A single scaled right read gives
connectivity on all bits. Without reads the last bit per tape
is conserved. In either case commutators spread across a marker.
The [interaction rank](RANK.md) is at least $k$ for
$n\ge4k+7$ and generic ordinary hop near the tied value.
The proof counts shortest walks between two contacts.
At the [exact tied hop](ENDPOINT.md) both the interaction
and a third nested commutator have rank at least of order
$\log n$ for every sufficiently large length.
A [bounded-depth comparison](LOCAL.md) controls the
full physical model through sixth order with error
$O(\epsilon^8)$ per site for sufficiently large finite
upper scales, uniformly in the number of tapes.
The [thermodynamic limit](THERMAL.md) gives the interacting
tape free energy on the sixth-order scale, an intermediate
$n\log 2$ entropy per cell and physical marker order at
sufficiently separated fixed finite couplings.
On the [spacing scale](SPACING_GIBBS.md) local Gibbs
states converge to a renewal process with explicit gap
probabilities. A second entropy plateau has value about
$0.708$ per physical site in natural units.
