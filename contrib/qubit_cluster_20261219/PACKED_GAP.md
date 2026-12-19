# A uniform gap above the alternating doublet

**[Proved at fixed microscopic couplings.]** Use the
[physical qubit chain](REDUCTION.md) at fixed
$u\ge139/200$ and $a=(\mu-4u+14/3)/2>0$. For all
sufficiently small fixed $0<|\epsilon|$ and all
sufficiently long even rings, **exactly two** levels,
counting multiplicity, form the lowest band. They
have momenta $0,\pi$, both have particle parity
$p=(-1)^{L/2}$, and their separation is at most
$C\epsilon^2 e^{-cL}$. Measured from the unrestricted
minimum in physical units, let $\Delta_-$ be the lowest
energy in parity $-p$ and $\Delta_+$ the lowest energy
in parity $p$ outside the doublet. Then
$$
 \begin{aligned}
     \frac{2\Delta_-}{\epsilon^2}&=2a+O(\epsilon^2+L^{-2}),\\
     \frac{2\Delta_+}{\epsilon^2}&=4a+O(\epsilon^2+L^{-2}).        \tag{58}
 \end{aligned}
$$
Thus this side of the packing edge has no further
gapless mode. Neither the [moving crossover](SHIFT.md)
nor the proposed finite-density two-mode phase is
included in the fixed-$a$ claim.

## A translation-invariant reference operator

Use the [physical rotations](REDUCTION.md#local-expansion-and-competing-sectors)
through physical degree four as exponentials of sums,
before the site-dependent gauge. All preserve translation
and parity. Scale by $2/\epsilon^2$, subtract the
[packed scalar](PACKED_CANCEL.md) through physical degree
four, and take $H_0$ to be the polynomial through scaled
degree two. The remainder is an exponentially local
interaction of strength $O(|\epsilon|^3)$ uniformly in
ring length. To see this, each generator is a bounded
finite-range sum before multiplication by its small
parameter. At the $j$th commutator the current support
has length at most the starting range plus $Cj$,
so there are at most $C'(1+j)$ overlapping terms.
For a total of $k$ brackets this bounds the sum of
norms per initial centre by $C^k k!$. The finitely
many exponential series supply the factorial denominators:
summing over distributions among $s$ stages adds at
most $s^k$ after their cancellation. An exponential
support weight and conversion to per-site sums add
only another exponential factor. The series therefore
converges absolutely for sufficiently small coupling;
its discarded degrees start at five before rescaling.

The commuting large part is $2D_{\rm phys}/\epsilon^2$.
The remaining bounded terms commute with $D_{\rm phys}$.
On the blockade subspace the polynomial is
$$
                 G+a h+\epsilon B+\epsilon^2\widehat C
$$
in the local gauge, where $h=\sum [00]$.
All terms annihilate the two alternating words by the
[protected-column computation](PACKED_CANCEL.md).
The [cyclic embedding](PACKED_ORDER.md#returning-the-positive-windows-to-the-qubits)
gives $G\ge0$ and also bounds the sum of adjacent hole
pair tests by $C G$. Indeed (34) dominates a positive
multiple of the nearest hole Laplacian whose bond value
on two holes is 2. The same embedding applies to this
inequality before restoring the physical phases.
The source $B$ exchanges $10010$ and $00000$ on legal
words with empty neighbours. Thus its form is bounded by
$C\sqrt{\langle h\rangle\langle G\rangle}$ by Cauchy-Schwarz
and the just noted adjacent-hole payment. Both ends of
every grouped entry of $\widehat C$ require a nearby
defect by the same column computation. Its diagonal
on alternating neighbourhoods is zero after telescoping.
Consequently $|\langle\widehat C\rangle|\le C\langle h\rangle$.
We obtain on the blockade
$$
                  H_0\ge \tfrac12 G+(a-C\epsilon^2)h.            \tag{59}
$$

On the full space the same comparison without the $G$
term holds with an additional $\epsilon^{-2}D_{\rm phys}$
on the right. Indeed use [the local gating
argument](REDUCTION.md#local-expansion-and-competing-sectors).
The bounded entries near failed $11$ bonds cost at most
$C D_{\rm phys}$, since their local sums conserve the
penalty and boundedly many terms meet each failure.
After gating, in a block with a fixed failure set, map
the endpoints of those bonds to zero. This is an
isometry to the blockade, agrees away from those bonds
and changes at most $C D_{\rm phys}$ of the bounded
terms. It can only increase the $00$ count. This proves
the whole-space lower bound.

## Transporting the two levels

Let $D_*=\sum([00]+[11])$. By (59) and the full-space
extension, $H_0$ satisfies the
[periodic product gap criterion](../periodic_product_gap_20261219/README.md)
with $b=2$ and, for example, $g=a/2$ for small enough
coupling. Its large diagonal penalties commute mutually,
and all other interactions have uniformly bounded
exponential norms. Apply the criterion to the remaining
$O(|\epsilon|^3)$ perturbation. It supplies the two-level
band with the claimed translation and parity labels.
The [exponential momentum pairing](PACKED_ORDER.md)
then improves the band width to the exponential estimate.

After the transport and scalar subtraction, the additional
form error is bounded by
$C|\epsilon|^3(D_*+L^{-2}I)$ in scaled units. For a vector
orthogonal to the two products, configurations without
$11$ satisfy $h=L-2N$. Hence $h$ is at least two in
parity $-p$ and at least four in parity $p$. A single
$11$ already costs more than either threshold at small
coupling. This proves both lower bounds in (58) after
subtracting the new doublet minimum, itself within
$O(|\epsilon|^3 L^{-2})$ of the subtracted scalar.

For the reverse bounds take $h=2,4$ respectively. Partition
the $M=(L+h)/2$ token positions into that many intervals
with lengths comparable to $L$, leaving fixed buffers
between them and at a parsing seam. Put a single hole
in a normalized Dirichlet sine wave on each interval.
Concatenate tokens starting at a fixed physical origin,
with a particle token first and last. All words have
the same physical length and are orthogonal. Use the
negative-hop gauge inside this open cut. There are no
adjacent-hole terms, so $\langle G\rangle=O(L^{-2})$
by the sine energies. A seam move makes no contribution
since no hole approaches the seam. The source has zero
expectation at fixed count, and the remaining reference
correction costs $O(\epsilon^2 h)$. The transport error
fits the claimed bound. These trial vectors are orthogonal
to both products and have the required parity. The
variational principle proves (58).

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 packed_gap.py`
here with NumPy and SciPy, a few seconds. The
[finite check](packed_gap.py) compares both parity gaps
in the full physical matrices with the leading blockade
operator for $u=1$, $\mu=1/2$, lengths 8, 10 and 12 and
pairing strengths $0.08,0.04$. The [scaled gap errors](packed_gap.txt)
decrease by about four per halving. This is a check of
the finite-ring approximation. The uniform separation
uses the analytic argument and the
[integer verification](HOLES.md#reproduction).
Codex GPT-6, 2026-12-19. No independent review.
