# Opposite heads may share a tape

**[Proved, effective cell model.]** In the [successive
release construction](README.md) the whole-tape exclusion
can be replaced by noncrossing motion, with a further
weak-read limit. Keep $\delta=-1,\Delta=1$, the ordinary
hop one, and the flip hop $t$. Change both far turns to
$\sqrt t$ times their Pauli matrices. Use the internal
spectator term at $\epsilon^4 t^3$. On any fixed ring
of at least three cells take first the fourth coefficient
in $\epsilon$, then its first data-dependent term in $t$.
This is of order $t^3$ and has exactly the same transfer
as the original leading small-read limit after accounting
for the power change. Thus the free infinite coefficient
still has $c_L=c_R=n/2$ for every even $n\ge2$.

Allow one head from each end at strictly ordered cuts
$i<j$. A move or insertion violating this order is
omitted. An arriving head acts on its own species and
the physical bits as before, with no other modification
of the independent leg operators. A tape now has
$1+4(n+1)+4\binom{n+1}{2}$ head states, times $2^n$
for its bits. There is still one two-state record per
cell. This assumption allows a local hard collision
in the position variables. It retains the orientation
labels and the other hypotheses of the effective chain.
No fixed microscopic dimension is claimed.

## The shared-tape return

Take $0<t<1/4$. A row bound still costs at least
$2-2t-\sqrt t$ per head before the joint discount,
which removes at most $1/2$ per head. The fourth-order
analysis changes only when different junctions emit
onto the same tape. The middle inverse then acts on
the ordered two-head path, and the incoming and outgoing
maps include the projections onto allowed cuts.
The two records are independent. As before only the
plus component can survive after the first record
becomes neutral. Thus both species at injection and
return are traced independently with uniform weights.

Use the near-end gauge on both legs. For the head from
the left (the $R$ leg of its junction), multiply species
A at cut $i$ by the bit parity on $1,\ldots,i$. For
the other head at cut $j$ multiply A by the bit parity
on $j+1,\ldots,n$. No gauge factors overlap and neither
changes a read by the other head. The gauge is identity
for the inserted head. In terms of
$\alpha_k=Z_{<k}X_k$, $\widetilde\alpha_k=iP\alpha_k$
and total tape parity $P$, direct application of the
[physical rows](../edge_readout_20261219/README.md#specification)
gives the following entries with their strengths removed.

| Head origin | Ordinary hop | Read on edge $k$ | Far turn |
|---|---|---|---|
| Left | $-I$ | $X_c\alpha_k$ | $Y_c P$ |
| Right | $-I$ | $Y_c\widetilde\alpha_k$ | $X_c P$ |

For example, on the second row the rightward A-to-B
read is $X_k Z_k Z_{>k}=-iY_k Z_{>k}$ and the B-to-A
entry is its adjoint. Since $\widetilde\alpha_k=-Y_k Z_{>k}$
this gives the stated matrix.

Expand all three inverses around the ordinary hops
and scalar costs, which have a uniform positive gap on
the finite path spaces. Near zero this is a convergent
series in the two strengths, with real scalar coefficients.
For each head the spin trace vanishes unless both the
number of reads and the number of turns are even. When
both are even its spin factor is real. With zero reads
only the identity survives on the data since the total
power of $P$ is even. With two reads both belong to
one head. Move the parity factors through the reads,
paying only signs. The resulting products are either
scalars or products of distinct generators in **one**
of the two Majorana lists. The latter products are
anti-Hermitian. Their coefficients are real and the
whole return is Hermitian at each bidegree, so their
sum vanishes. Every nonscalar shared-tape term therefore
costs at least $t^4$.

On distinct tapes the terminal vectors still require
one read and one turn and start at $2t^{3/2} f$.
Indeed only odd counts of each insertion contribute
to the species diagonal vector term, by the two
anticommuting species axes. The leading profiles
are exactly those in the [Gram proof](README.md#rank-at-additive-and-discounted-prices)
and the remaining terms are $O_n(t^{5/2})$ in the
same weighted norms by the heat expansion. The
$t^3$ coefficient is consequently unaffected by the
extra sectors.

## The fourth read can matter

At zero turn strength on four bits, the shared-tape
piece in the fourth release coefficient has
$$
 [t^4]\langle1111|H_{\rm shared}^{(4)}|0000\rangle
 =\frac{6136694859255808}{1996970916537002921959922741}.
$$
This entry also contributes at order $t^4$ with
turns $\sqrt t$, since every read changes at most
one bit and the turns change none in the physical
basis. Thus using the same small parameter for read
and turn would put a nonscalar shared-tape term at
the desired order on this example.

Run `python3 collision.py` and `python3 collision_exact.py`
in this directory with NumPy, SciPy and
[python-flint](../d4_crossings_20261219/requirements.txt),
a few seconds. The [first test](collision.py) constructs
the one- and two-head matrices in the physical bit basis.
It Taylor expands the solved single-head columns, inserts
the other head at an allowed cut and expands the joint
inverse on their sum. The negative quadratic form is
averaged over both injected species. [Results](collision.txt)
at fixed turns .37 show the first nonscalar entries at
four reads on four and five bits. The [exact version](collision_exact.py)
at zero turns uses integer entries and separate rational
inverses on the connected components of the scalar
walk. It evaluates just the displayed entry by the
same power-series recursion. [Output](collision_exact.txt).
Codex GPT-6, 2026-12-19. No independent review.
