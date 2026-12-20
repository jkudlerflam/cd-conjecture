# One wall flip and one side of the spectator chain

**[Proved.]** The four-state [fixed-pin bond](FIXED.md)
can use **21** generic reversible matrix-unit pairs.
Adding [both ordinary controls](OFFPIN.md) gives **29**.
In particular the [nine](NINE.md), [ten](TEN.md) and
[eleven](ELEVEN.md) leading free Virasoro charges have
the same certified velocities and physical conclusions
at these reduced counts (21 for nine with no added
ordinary controls, 29 for ten and eleven). The diagonal
counts and number of real parameters are unchanged.

Use the same one-site translation-invariant nearest-neighbour
Hamiltonian, even tape length $n$, real invertible walk,
gapped path and spacing hypotheses, and fixed $g>0$. The
pin price is kept bounded as $U$ grows. Keep every other
control and all scale limits of the chosen member. This
saves three literal transitions in the specified bit
basis. It leaves the large hierarchy, tiny velocities and
precision requirements in the higher-charge examples.
No equality of the full finite-coupling spectra is claimed.

## Bond replacements

On the $YX$ group replace the pin term by
$$
          \frac g2 I+g\,|0\rangle\langle0|\otimes Y .
$$
Here $X,Y,Z$ in operators are bit Pauli matrices.
Compared to $g(I+Z\otimes Y)/2$ this saves one reversible
pair. The difference is $g(I\otimes Y)/2$, anticommuting
with $X\otimes X$. It has zero compression on the
**entire** allowed wall space. Keep the same high penalty.
In the [local high elimination](ORDER.md#local-high-elimination)
the difference is bounded, with every entry requiring
a nearby high fault on at least one end: on isolated
walls it toggles the high label and otherwise there is
already a singleton. Its commutator with the high
rotation has local size $O(U^{-1/2})$. The original
difference costs $O(1/U)$ per site after a fraction of
the local high prices by the same absolute-matrix estimate.
One need not commute the new pin with the high test.
This proves that the isolated allowed price and both
wall channels are unchanged at the required accuracy.

Use only the $YY$ spectator:
$$
                     -\lambda P_{YY}(X\otimes Y).
$$
It connects the two complementary bit pairs on $YY$.
This saves the two other pairs on $XX$. At a head
its $X$ flips the required $Z$ label. At a wall its
$Y$ on the first wall site flips the required $X$
label. Both compressions vanish even when the excited
wall label is retained. In particular there is no
spectator process leaving one pin excited.

The literal pair counts are now two high exchanges, one
pin flip, eight swaps (four for each source), eight walk
pairs and two spectator pairs, plus eight for the optional
ordinary shifts. There are eight generic diagonal positions.
The pin flip that remains is twice as large in modulus as
one original pin flip. With the normalization of [the twenty-bit member](TEN.md#exact-physical-inputs)
the ten real controls with the two ordinary shifts and
the high exchange ratio $U/(2|h_{11}|)$ are as before.

## Why the leading active operator survives

In the [earlier spectator calculation](../d4_crossings_20261219/EARLY.md)
the head position $j$ counts bits already on the $X$ side.
Only the pair of data bits $i,i+1$ with $j<i$ lies
wholly on the $Y$ side. Thus instead of $I-N_i$ one
uses $\sum_{0\le j<i}N_j$, where $N_j$ projects onto
position $j$. Both bits are on the same side, so the
prefix transformation leaves the Pauli product unchanged.
Writing $S_i=i_{\rm im}B_i B_{i+1}$ as there, the
first coefficient on the selected path becomes
$$
       \sum_{i=1}^{n-1}\Big(\sum_{j<i}p_j\Big) S_i ,
$$
where $p_j$ is the ground probability at $j$. Every
coefficient is at least $p_0>0$ by strict subpath
lowering with invertible hopping. They need not be
uniform in $n$.

The even open skew chain remains gapped and has the
same ground parity. Indeed interpolating the old
coefficients to these positive coefficients keeps the
Pfaffian, a product of the odd edge weights, nonzero.
On each good cell this gives a unique spectator state
in its factor. The path ground state and the active
Clifford generators are unchanged. The shift return
uses the spectator only through its parity and the
vanishing of terms odd in a single cell, as seen in
[the contraction rules](QUADRATIC.md),
[the fixed bits](FIXED.md#the-excited-pin-channel) and
[the ordinary interference](ORDINARY.md). Thus the
active links and parity sign are exactly the same.
The internal spectator return is scalar by the same
polarization in **arbitrary position fields** as in
[the original proof](FIXED.md#earlier-spectator).
The new cumulative weights still give real symmetric
expectations of $S_i S_j$ by the same alternating
real and imaginary Jordan–Wigner representation.
A spectator and a wall displacement cannot return
together. The spectator energy and scalar return can
change and should be included in the new energy origin.

In the [uniform comparison](WINDOW.md) only the internal
part of the one-cell spectator assignment is now needed.
The generators are bounded by the path gap as there,
and the remaining positive spectator gap in the
coefficient is fixed for each selected member. Thus
the same absorption estimates give per-site error
$O(\lambda^3+U^{-1/2})$. The fixed-coupling wall order
and the moving thermal and entropy windows follow
with the same leading link and possibly different constants.
The fixed-coupling CFT and unbounded charge questions
remain open.

## Verification

Run `OPENBLAS_NUM_THREADS=1 python3 shorter.py` here
(NumPy and python-flint 0.9, about a second). It checks
the wall compression, builds the restricted spectator
directly in the physical bit order and checks the pin
and spectator statements on two- and four-bit paths.
It checks the full two-cell return with and without
ordinary shifts for symmetric and asymmetric walks at
zero group field. The maximum error after scalar
subtraction was below $8\cdot10^{-13}$.

Codex GPT-6, 2026-12-19. No independent review.
