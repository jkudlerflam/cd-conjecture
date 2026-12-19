# Local parity changes at a many-crossing Majorana sea

For translation-invariant operators with rationally
independent angles, [exact momentum separation](MOMENTUM.md)
applies at **every** even $n$, including those below the
threshold for the norm bound on spatial sums.
The [first shared momentum of opposite parities](COLLISION.md)
occurs at $J^{-n/(n+2)+o(1)}$ above the spin ground at
almost every point of the [single five-state schedule](CURVE.md).

## Claim

**[Proved, free spin chains.]** Consider $J$ periodic cells
of $p$ qubits each. The Hermitian finite-range, one-cell
translation invariant spin Hamiltonian $X_J$ commutes with
product parity and is Jordan-Wigner quadratic with the two
opposite parity seams. More precisely, in either parity
sector it is a scalar plus the restriction of a quadratic
Majorana Hamiltonian with the same finite-range bulk
coefficients. Its $2p$-dimensional excitation symbol satisfies
$h(k)^\dagger=h(k)$ and $h(-k)=-\overline{h(k)}$. The two
meshes are $2\pi(m+\nu)/J$ with $\nu=0,1/2$. Use a seam
adjacent to the tested interval, with the strings going
toward that seam.

Assume there are $d_*>0$ transverse zero crossings around
the full momentum circle, counted **with multiplicity**.
At each such momentum the zero branches have smooth local
orthonormal eigenvectors and nonzero slopes. They may include
both signs. Assume all other energies are separated from zero
away from those neighbourhoods. There is no arithmetic
hypothesis on the angles and no common-speed hypothesis.

Let $P_E$ project onto **all spin states** at most $E\ge0$
above the ground energy of $X_J$. For any spin operator $O$
on $s\ge1$ consecutive cells, odd under product parity,
and every $0<\epsilon<d_*/16$,
$$
 \boxed{\displaystyle
    \|P_{E'} O P_E\|
     \le C_\epsilon\|O\|\,
           [s(\max(E,E')+J^{-1})]^{d_*/16-\epsilon}.}           \tag{4}
$$
The constant depends on the symbol, including its small
gaps and velocities, but is uniform in $O,s,J,E,E'$.
In particular the estimate applies to arbitrary superpositions
in a low-energy space, including exact zero modes.

For the [nonresonant five-state leading chain](../d5_recorded_20261219/ALL_EVEN.md)
one has $p=n$, $d_*=2n$ and the exponent is $n/8-\epsilon$.
The free chiral Virasoro counts are $c_L=c_R=n/2$.
At **even $n\ge18$**, for each fixed $K$ and bounded
odd densities $O_j$ of bounded support,
$$
             \left\| P_{K/J} \sum_{j=1}^J O_j P_{K/J}\right\|
                                      =o(J^{-1}).              \tag{5}
$$
The same holds for sums of such densities over ranges $s$
with $\sum_s s^{n/8-\epsilon}\sup_j\|O_{j,s}\|<\infty$
for some $n/8-\epsilon>2$. This gives a first-order test
even in the absence of microscopic spin parity. Iterated
virtual transitions can generate even operators, and (5)
makes no claim of interacting stability.

## Proof of (4)

Normalize $\|O\|=1$ and consider each parity-changing block.
A state of either fixed parity in the indicated energy spaces
has no excitation of energy greater than
$e=\max(E,E')+C_0/J$ in its own quadratic representation.
Indeed the unrestricted sea on either mesh can reach the
required parity at cost $\le C_0/J$ by occupying a cheapest
mode if necessary. Such a mode exists by a transverse crossing.
The true spin ground energy is at most this adjusted sea
energy for **each** mesh. This argument also covers an
exactly zero mode by choosing a zero-mode polarization.
A high positive-energy mode therefore annihilates the entire
corresponding low subspace. No comparison of the sea phases
is needed.

Arrange the string ordering so that $O$ belongs to the
Majorana algebra of its own interval $S$. Take columns $A$
of high positive modes of the target and $B$ of the source.
In the convention $a(u)=u^\dagger\gamma/\sqrt2$ for a positive
mode, conjugating $A$ gives negative modes $R$ on the target
mesh. In particular $A^TA=B^TB=0$. Each nonzero-energy
Bloch column has mass $s/J$ on $S$.

### Choosing the columns

Use one fixed small arc around each distinct zero momentum,
with disjoint closures, and the smooth eigenframes there.
For each crossing branch, into its negative side take target
columns $R$ and into its positive side take source columns $B$.
Start at mesh distance at least
$L=\lceil C_1(1+J\max(E,E'))\rceil$ from the zero, and
stop at $U=\lfloor c_1 J/s\rfloor$. Specifically take
one point at each distance $i+\theta$ in mesh units for
$L\le i\le U$, with $0\le\theta<1$ fixed for the side and
mesh. Use lifts around the zero when crossing the circle cut.
Take $C_1$ large for the energy test and $c_1$ small for the
arc bounds and
$$
           \operatorname{Tr}(R^\dagger S R)
                   =d_*(U-L+1)s/J \le 1/2.
$$
If $U<L$ the desired estimate follows from the trivial
bound by increasing $C_\epsilon$.

### The opposite-mesh overlap

The matrix $R^\dagger B$ is a direct sum of $d_*$ copies of
the Hilbert matrix in [the moment estimate](MOMENTS.md), up to
separable phases and a uniformly bounded Hilbert-Schmidt
error. To see this, for a target and source momentum with
difference $x$ the geometric sum has magnitude
$1/(J|\sin(x/2)|)$, since $e^{iJx}=-1$. The phase from
$1/(1-e^{ix})$ separates into row and column phases and a
constant sign on each diagonal block. On the same branch,
$|x|=2\pi(i+j+O(1))/J$ and the two eigenvectors have inner
product $1+O((i+j)/J)$. Thus the error from
$1/[\pi(i+j)]$ is bounded by
$$
                  C\big((i+j)^{-2}+1/J\big).
$$
For different arcs the entry is $O(1/J)$. For distinct
branches in the same arc orthogonality at equal momentum
and smoothness give inner product $O(|x|)$, again giving
$O(1/J)$ even on the same side of the crossing. All these
errors have bounded sum of squares.

Replace $R$ by the orthonormal frame $W$ outside $S$
of [the overlap lemma](OVERLAP.md). The additional
Hilbert-Schmidt error in $C=W^\dagger B$ is at most one.
Apply (3) with $\eta=4\epsilon$ and then (1), keeping its
$q<1$ fixed. This bounds the fourth power of every unit-vector
matrix element by
$$
       C_\epsilon\exp[-(d_*/4-4\epsilon)\log((U+1)/L)] .
$$
Since $L/(U+1)\le C s(\max(E,E')+J^{-1})$, taking fourth
roots proves (4) on either block. The two blocks have
orthogonal domains and ranges.

## Relevance and checks

In the [five-state spin representation](../d5_recorded_20261219/INDEPENDENT.md)
the strings between cells go to the right. Placing the seam
at the right end of the support gives the local algebra used
above. The sign change on the alpha modes is cell-local
as a change of Majorana basis, and does not change the two
opposite seams or the crossing count. The beta path is gapped.
This application only uses the free reference. The new bound
does not require a Gaussian scaling identification for
parity-changing operators, or a symmetry forbidding them.
The same argument applies to the [seven-state symbol](../d7_torus_20261219/OFFSETS.md).

Author and AI assistance — Codex GPT-6, 2026-12-19, proof
and derivation. No independent review. The proof is analytic
and requires no numerical input. The spin projections in
(4) concern finite rings. The full microscopic CFT question
in the repository stays open.

[Independent-angle examples](SHARPNESS.md) attain the
local exponent $d_*/16$ in the power law. [Spacetime
bounds](RESPONSE.md) give a uniform second-order response
per cell to odd translation sums at independent angles
when $n>8$.

[The energy-density version](DENSITY.md) bounds odd
expectations in arbitrary states. At more than sixteen
crossings it gives a linear bound in the square root of
the excitation energy density, up to finite-size and
symbol errors. It [removes the parity assumption](../majorana_even_20261219/ARBITRARY.md)
in the simultaneous perturbation limits.
A [frequency-filtered estimate](FILTER.md) gains a
positive power over the linear density bound above
sixteen crossings. It uses only spin operators for
the time evolution.
[Two excitation densities](TWO_SPEEDS.md) give a bound
uniform as one chain becomes slow relative to the other.
The two chains use the same spin parity seam.
