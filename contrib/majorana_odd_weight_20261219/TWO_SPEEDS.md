# Odd observables controlled by two excitation densities

**[Proved, free spin reference.]** Consider the
[opposite-seam setup](README.md#claim) with a fixed
orthogonal splitting of the within-cell Majorana
coordinates into two even sets $F,S$. The free symbol
is a direct sum on these sets. It is important that
the boundary twist is determined by **one total spin
parity**. Assume each symbol satisfies the transverse
crossing hypotheses there, with $d_F,d_S>0$ signed
zeros around the circle, counted with multiplicity.
Energies here are measured separately in fixed units
for the two symbols.

For an arbitrary spin state define $e_F,e_S$ to be
its excitation energies per cell in the respective
sets, measured from their unrestricted seas on each
twist and averaged with the two parity weights.
Consider any parity-odd spin contractions $O_j$
on $s$ consecutive cells starting at $j$. Set
$$
        M=\left(J^{-1}\sum_j|\langle O_j\rangle|^2\right)^{1/2}.
$$
For $0<p<\min(1,d_F/16)$, $0<q<d_S/16$ with $q\ne1$,
and any $s/J\le R\le1$,
$$
 M\le C_{p,q}\left[
      R^{p-1}s\sqrt{e_F}
    + R^p\min\{1,[s(\sqrt{e_S}+1/J)]^{\min(q,1)}\}
                         \right].                               \tag{18}
$$
All constants are independent of $R,s,J$ and of the
state, including any parity coherence.

In particular, if $d_S>16$, $0<t\le1$, choose
$R=\max(\sqrt t,s/J)$. Then
$$
 M\le C_p s(\sqrt t+s/J)^p
                  \left(\sqrt{e_F/t+e_S}+1/J\right).             \tag{19}
$$
This gains a vanishing factor over a bound from $S$
alone when $t$ is small and $s=o(J)$. For a reference
with energy $X_F+t X_S$, (19) is expressed in slow
energy units. The constants use the two **unscaled**
symbols, so sending $t$ to zero requires no uniform
lower velocity for their weighted sum.

## Mixed packet estimate

Use the [packet construction](DENSITY.md#retaining-finitely-many-modes-per-scale)
separately for the two sets. Choose a common small
arc cutoff $cJ/s$ in mesh units such that the
combined support trace of all target columns is at
most $1/2$. Use the same sufficiently large integral
block ratio $B$ in both sets, with blocks
$[L,BL)$ for $L=1,B,\ldots$ inside the cutoff.
Write $K$ for their number, so $B^{-K}\asymp s/J$.
The largest block comes first. Retain the Hilbert
eigenvectors above a small cutoff as in (16) there.

If source and target obey the vacuum conditions on
the first $a$ blocks in $F$ and first $b$ blocks in
$S$, the norm of each odd matrix element between the
two compressed parity sectors is at most
$$
                       C B^{-ap-bq}.                            \tag{20}
$$
Indeed the overlap of the selected negative target
and positive source frames before removing the local
support is block diagonal between $F$ and $S$.
This uses the cell splitting even at coincident
crossings. For $I-z C C^*$ on their combined overlap
$C$, choose a common $z<1$ sufficiently close to one
in the [moment estimate](MOMENTS.md). The two ideal
negative log determinants add. The
[compression argument](DENSITY.md#retaining-finitely-many-modes-per-scale)
applied to their complete blocks gives at least
$4(ap+bq)\log B$ with **positive slack per block**
since $4p<d_F/4$ and $4q<d_S/4$. Choose $B$ large
and the retained eigenvalue cutoff small as there.
Both the mesh approximation and moving the entire
target frame off the interval have bounded
Hilbert-Schmidt error, uniformly in $a,b$. Thus
the log determinant changes by $O(\sqrt{a+b}+1)$,
absorbed in the slack and a constant. Apply the
[two-copy bound](OVERLAP.md) and take fourth roots.
This proves (20) on the spin space and after tensoring
with any purifying space.

## Inserting the blocks in two stages

Translate the state coherently to the tested seam as
in the [density proof](DENSITY.md#how-often-can-a-retained-mode-be-occupied).
For the next block after $a$ in a set $D=F,S$,
the root mean square norm removed on either side
is at most
$$
                      C\min(1,s B^a\sqrt{e_D}).
$$
In fact the packet uses frequencies of energy
comparable to $B^{-a}/s$ in the corresponding
unscaled symbol. Equation (17) there at zero symbol
error uses only occupations from that same set.
It applies with the total spin twist, even in
the presence of arbitrary excitations in the other
set. Projections previously inserted on that side
commute with the new ones, hence cannot increase
the removed norm.

Stop in $F$ after $A\le K$ blocks with
$B^{-A}\asymp R$. By (20) with $b=0$, telescoping
the changes of each parity-changing amplitude first
on one side and then on the other costs at most
$$
 C\sum_{a<A}B^{-ap}s B^a\sqrt{e_F}
            \le C R^{p-1}s\sqrt{e_F}
$$
in root mean square. Keep these $A$ projections on
each side while inserting **all** the $S$ blocks.
The remaining cost including the final amplitude is
at most
$$
 C B^{-Ap}\left[
      \sum_{b<K} B^{-bq}\min(1,s B^b\sqrt{e_S})+B^{-Kq}
                  \right].
$$
Split the geometric sums where the minimum changes
and use $B^{-K}\asymp s/J$. The bracket is bounded
by a constant times the minimum in (18).
This proves (18) for both directions together.
For (19) take $q>1$ and use $\sqrt t\le R$.
No spin parity averaging is performed before
estimating the odd expectation.

Codex GPT-6, 2026-12-19. Analytic proof, no independent
review or numerical input.
