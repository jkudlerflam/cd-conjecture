# Uniform defect-energy comparison on the microscopic vacancy lattice

**[Proved, via (34)–(35).]** This supplies a sufficient
common-bulk-subtracted comparison for
[issue 1](https://github.com/jkudlerflam/cd-conjecture/issues/1)
at half filling, also in the near-half regime below. It
bypasses the proposed low-frequency expansion. A bound on
the absolute spatial moment of the connected vacuum
coefficients is a separate question.

Use fixed $L,N$ on the labelled cover with $N/L$ tending
to $1/2$ or within $w(J/t)=o(\sqrt{J/t})$ of it in the
[order of limits of (27)](RESERVOIR.md). Use physical
energy units, $\alpha=1/2-2/\pi^2$. All estimates allow
arbitrary bounded contact matrices, with one common norm
bound. In particular no lower bound on the spectral gap
inside a cell is required.

## A comparison for two material patterns

Cut ports if needed. In each of two prescribed patterns
suppose each contact matrix then has the form
$$
        h_i=a_i\otimes I+I\otimes b_i,\qquad
        \widetilde h_i=\widetilde a_i\otimes I+I\otimes\widetilde b_i .
$$
The first factor describes the common exterior. Its spaces
are identified in material order. Assume
$\sum a_i=\sum\widetilde a_i$ and that the two lists of
exterior terms agree on a cyclic order-preserving matching
of $N-p$ entries. Matching positions need not have the same
rank. The second factor is the replaced part and may change
its dimension. Put $D=\sum(\|b_i\|+\|\widetilde b_i\|)$ and
$F=\min\operatorname{spec}\sum b_i$, with $\widetilde F$
defined similarly. For the cut energies,
$$
 \left|E-\widetilde E-J\alpha(F-\widetilde F)\right|
                    \le J\eta (D+p),\qquad \eta\to0.           \tag{37}
$$
This is uniform even for growing $p,D$ and arbitrary
separations. To restore the ports, a further absolute
error at most $J(\alpha+\eta)$ times the sum of all
removed port norms in both lists suffices.

Indeed the [fixed-count block comparison](../tagged_vacancy_20261218/COMPARISON.md)
drops the second factor at cost $J\alpha F$ with error
$J\eta\sum\|b_i\|$, and similarly on the other side.
The contact mean at the actual density differs from
$\alpha$ by $o(1)$, absorbed throughout in $\eta$.
By [(35)](ARRAY.md) move the $p$ unmatched exterior entries
into the unmatched places of the other array for cost
at most $J\eta p$. This takes at most $p$ moves by
keeping the matched cyclic subsequence fixed and successively
inserting each remaining element into the growing target
subsequence. The case of no matches can start with any one
element. Now the exterior lists agree except at these $p$
places and their **sum** agrees exactly. Use one minimizing
state in each direction and the single-contact estimate
on the differences at those places. The linear terms
cancel, leaving $O(J\eta p)$. Enlarge $\eta$ by a constant.
The same two trials on the port differences give the
port assertion. No change of the physical assignment of
onsite halves in either input model is needed.

For bounded-size replacements affecting $k$ cells or
interfaces with $D+p\le C k$, (37) gives precisely
$O(J k\eta)$ after subtracting the static difference.
If cell sizes grow, $D+p$ may instead count their total
length. The proof cancels the actual interacting exterior,
including its charge correlations, without estimating an
extensive energy twice.

## The 24-state candidate at fixed compatible count

Use the parameters in [D24](D24.md), also allowing
$\lambda=0$ with the corresponding field. Let $N$ be
divisible by 24. Denote the all-correct sector minimum
by $E_{\rm good}$. For a legal marked word with $k\ge1$
wrong cells of lengths $l_i$, write
$m=\sum_{i=1}^k l_i$. Then
$$
 E_{\rm word}-E_{\rm good}
       \ge J\left[\alpha\left(\sum_{i=1}^k D_{l_i}-4kB\right)
                                      -\eta m\right] .         \tag{38}
$$
At zero port the same statement with $B=0$ holds as a
**two-sided** estimate around $J\alpha\sum_i D_{l_i}$.

To verify the comparison, retain every correct cell
in the word in order. Replace the wrong cells by $m/24$
correct cells placed together at the first replacement,
removing the other intervals. This is an all-correct
pattern. On the old side cut all ports incident to
wrong cells, at most $2k$. On the new side cut both
ends of the inserted chain where applicable, and also
any ports newly joining retained cells across removals.
There are at most $2k$ such cuts. When no cell was
retained simply keep the entire new ring. On the old
side $F=\sum_i E_{l_i}^{\rm cell}$. On the new side the
empty-data product of vacuum path ground states gives
$\widetilde F\le m e_b$, with equality at zero port.
No cost per new internal port is necessary.

The complete legal cell spaces factor at the markers.
A switch K7 at the start of a cell is the identity on
the preceding marker. A boundary contact may contain
two onsite halves from different factors. Assign each
half to its own factor **at that same contact**. These
observations verify the tensor-sum hypothesis on every
bond after the cuts. The full sum of retained terms
is identical because the retained cells and all their
uncut adjacencies agree. Match the terms strictly inside
retained runs and all unchanged joins. Only $m+O(k)$
positions in each list can remain unmatched. Also
$D=O(m+k)$ by the fixed bond bound. Thus (37) proves
(38), absorbing constants into $\eta$. This works also
for length-one cells and adjacent wrong cells.

The [selector bounds](D24.md#constants-and-material-operations)
give $D_l\ge75\cdot10^{-6}|l-24|$ for all $l$, hence
$D_l\ge 3\cdot10^{-6}l$ for $l\ne24$.
Since $B<2\cdot10^{-6}$ and $\alpha>0.29$, for sufficiently
small fixed $J/t$ and all sufficiently large rings,
$$
         E_{\rm word}-E_{\rm good}\ \ge\
                    \tfrac14 J\sum_i D_{l_i}.                 \tag{39}
$$
Indeed $\alpha(1-8/75)>1/4$. This handles long wrong cells
with their length weight, uniformly and without restricting
how many other defects occur.

## Illegal and unmarked sectors

A legal word with no marker is all L or all R. The
material terms there are nonnegative. Compare the
free hopping minimum with the same charge sea times
the correct vacuum product. The latter gains
$J N(\alpha |e_b|+o(1))$ by the fixed-count contact
estimate, so these sectors lie strictly higher.
For any sector with $r\ge1$ mismatches, apply the
single-letter repair of [D24](D24.md#removing-a-mismatch-and-bounding-empty-marker-intervals)
to a minimizing vector. Its material saving is at least
2. Only a bounded number of contact terms change, and the
[fixed-count tagged estimate](../tagged_vacancy_20261218/README.md)
applies to the restricted array and the pulled-back
differences on its internal space. Thus the energy drops
by at least $J/2$. The trial has exactly $r-1$ mismatches
and may occupy several marker sectors. Take a minimum
over them and iterate. The gap above the all-correct
minimum is therefore at least $rJ/2$ on the cover.

All statements for differences of sector minima pass
to the physical cyclic quotient with an additive
$O(t/L)$ error for the full rotational families by the
[character estimate](../tagged_vacancy_20261218/INTERVAL.md).
In particular the sector gap survives there. The fixed
count result makes no choice of the occupied chemical
potential and proves no infrared or central-charge claim.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
