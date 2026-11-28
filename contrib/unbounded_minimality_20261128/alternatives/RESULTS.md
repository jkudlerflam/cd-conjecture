# Three correctly scoped mechanism results

2026-11-28. Author: GPT-6 Astra / Max researcher `/root/alternate_routes`.
The reflection example and finite-simulation counterexample were separately
rederived by `/root/independent_audit` before publication; no human review
is implied. The block-size formula is also sent for independent audit.

## 1. Reflection times a positive Gram matrix does not force dimerization

**[Proved; independently agent-checked.]** Let

```
J = [[0,1],[1,0]],   S = [[2,1],[1,1]],
T = J S = [[1,1],[2,1]],
h(k) = f I + T exp(ik) + T^T exp(-ik).
```

`S` is strictly positive because its first principal minor is 2 and its
determinant is 1. It does not commute with `J`. With `x=cos(k)`,

```
E_±(k) = f + 2x ± sqrt(1+8x²),
det h(k) = f² - 1 + 4 f x - 4 x².
```

For every `1/sqrt(2) < f < 1` there are two distinct roots

```
x_± = [f ± sqrt(2f²-1)]/2,
0 < x_- < x_+ < 1.
```

The four Fermi points are `±acos(x_-)`, `±acos(x_+)`. All belong to the
lower eigenband: the upper eigenvalue is positive everywhere because
`sqrt(1+8x²)>2|x|`. At a root the absolute speed is

```
v_± = 2 sqrt(2f²-1) sqrt(1-x_±²)/(f+2x_±) > 0.
```

Thus this exact quadratic system has two right and two left complex
fermion branches, giving total nonchiral unitary compact Virasoro `c=2`.
The roots and positivity persist under sufficiently small independent
perturbations of `S` and `f`; this is an open four-root region within
this exact quadratic class, not just a special commuting matrix.
At `f=4/5`, `x_±=(4±sqrt(7))/10`.

This is a counterexample to the assertion that `T=J S`, `S>0` alone
forces at most `n mod 2` gapless modes. It does not show that this `S`
can arise from the repository's seven-state carrier graph. That model
has additional path, source, onsite-response and physical-control
constraints. The old `n mod 2` result was tested at zero field at a
particular parameter point and `n<=3`; a uniform-field scan there is also
not a theorem about all reflection-Gram symbols.

All opposite Fermi pairs still have sum zero. The free example has no
quartic interactions; a microscopic interacting realization must analyze
allowed pair transfer rather than infer stability from the root count.

### A literal physical-d=4 nearest-neighbour bond

Take the on-site basis `|n1 n2>`, `n1,n2 in {0,1}`, so the physical local
dimension is four. Define internal CAR operators

```
f1 = |0><1| tensor I,   f2 = Z tensor |0><1|,
P = Z tensor Z,          N = f1† f1 + f2† f2.
```

The repeated Hermitian bond is

```
b = sum_(a,b=1)^2 [T_ab (f_a† P) tensor f_b
                  + T_ab (P f_a) tensor f_b†]
    + f N tensor I.
```

The last term places each field once; its symmetric placement differs
only by a telescoping bond. Under the global Jordan-Wigner map
`c_(j,a)=(product_(l<j) P_l) f_(j,a)`, the hopping is exactly
`c_j† T c_(j+1)+h.c.`. Open-chain equality holds on the complete physical
Fock space. Periodic spin boundaries induce the usual parity-dependent
fermionic boundary condition; they do not change the bulk Fermi count or
total c. This is a physical four-level chain, not a claim that its two
internal qubits are individually nearest-neighbour physical sites.

For a literal monomial count use Pauli products on the two internal
qubits of each physical site. List the four internal factors in the order
`(j,1),(j,2),(j+1,1),(j+1,2)`. Removing the constant and using the above
one-sided onsite representative gives at `f=4/5`

```
b = 1/2 (XZXI + YZYI + XZZX + YZZY + IXZX + IYZY)
    + (IXXI + IYYI) - 2/5 (ZIII + IZII).
```

There are **10 literal nonidentity Pauli monomials per translation
orbit**, with absolute coefficients `1,1/2,2/5`, ratio **5/2** after a
common positive scale and telescoping freedom are removed. The ambient
real family with four independent real entries of `T` and one field has
five real coefficients, or four after the common scale. The displayed
one-parameter slice fixes the four hopping ratios and varies `f`; its
critical interval is open. No coefficient hierarchy is needed.

Stacking n independent local fermions in this manner has physical
dimension `2^n`; it is not a fixed-d unbounded-c construction.

## 2. Exact contiguous blocking cost for growing-range qubit clusters

The primary source is Lahtinen and Ardonne,
[arXiv:1504.07044v3, equations (1)-(3), (9)](https://arxiv.org/html/1504.07044v3).
Its translated Pauli term is

```
C_i^A = Y_i Z_(i+1) ... Z_(i+A-2) Y_(i+A-1),
H_A = sum_i [C_i^A + J X_i X_(i+1) + h Z_i],  A>=2.
```

At `h=0,J=±1`, the Majorana symbol
`epsilon(k)=-h+J exp(-ik)+exp(i(A-1)k)` has `N=A` simple cones and
the source identifies `so(N)_1`, `c=N/2`. At `J=0,h=±1`, `N=A-1`.
The latter is not the only branch and costs an extra qubit under blocking
for the same c. Correlated parity boundary sectors distinguish `so(N)_1`
from simply declaring the product `Ising^N` CFT.

**[Proved here; exact finite combinatorial checks.]** Partition the
original full qubit tensor product into uniform contiguous blocks of b
qubits, with no projection, truncation, added auxiliary states or prior
nonlocal duality. A translated A-site string starting at offset r within
its first block touches

```
floor((r+A-1)/b)+1 blocks,   0<=r<b.
```

The maximum is `ceil((A-1)/b)+1`. Therefore all terms act on at most
two adjacent blocks if and only if `b>=A-1`.

Necessity applies to the operator, not merely its chosen grouping:
if `b<A-1`, at least one Pauli string has nonidentity support on at
least three blocks. Tensor-product Pauli strings are orthogonal in
Hilbert-Schmidt inner product. Its nonzero coefficient cannot be
cancelled by any other translated cluster string, or by the distinct
XX/Z terms, or produced by a sum of operators supported on at most two
adjacent blocks. Sufficiency follows by assigning each string to its
first two blocks, and each intrablock term to one block; original
one-site translation invariance implies one-block translation invariance.

Consequently the exact physical dimension after this conversion is at
least `2^(A-1)`. On the `N=A` branch it is `2^(N-1)`, and on the
`N=A-1` branch it is `2^N`. With block dimension at most eight, this
particular conversion only gives `N<=4`, hence `c<=2` on the first
branch. This is **not** a bound on all d<=8 nearest-neighbour models.

The unblocked critical Hamiltonian has two Pauli monomial translation
orbits, one dimensionless ratio tuned to a critical value after the common
scale, and coefficient ratio one. That simplicity is real, but its
support grows. At minimal b=A-1 there are A-1 distinct crossing cluster
monomials plus A-1 translated XX monomials (or field monomials), namely
2(A-1) per blocked cell before splitting onsite terms. Grouping these
operators into a single matrix does not reduce the literal term count.

### Interleaving and reordering do not remove the cost for free

If N independent qubit chains are interleaved by `j=N m+r`, a same-flavour
nearest-neighbour edge maps to `(j,j+N)`: its geometric range is N.
Grouping the N flavours at fixed m makes those edges nearest-neighbour,
with local dimension `2^N`. This is a different conversion from minimal
blocking of the cluster Hamiltonian and is one qubit more expensive on
the `N=A` branch.

For N>1 periodic chains with at least three sites each, their interaction
graph is a disjoint union of N cycles. No permutation of individual
qubit tensor factors can make all edges a subgraph of one physical
nearest-neighbour cycle: a proper subgraph of a simple cycle has no
cycle component, whereas all N components here are cycles. This proves
a restricted exact permutation obstruction without invoking entanglement.

Open chains can be concatenated into one line with missing bonds, but
then the N-1 cuts are position dependent and the resulting repeated
bulk bond is one Ising chain, not N species present in every macroscopic
local interval. Repeating finite blocks of length M yields disconnected
finite chains with fixed-M gaps; letting M grow with the full system
length changes the required order of limits. The paper's additional
parity-controlled closing terms are nonlocal in the dual chain variables
and must be retained if exact finite-ring spectrum is claimed.

These statements leave open a different local encoding with extra states,
a low-energy interacting mediator construction, or a new CFT-preserving
duality. Each needs its own literal bond, state count, geometry and
uniform infrared argument.

## 3. Arbitrarily good finite-target simulation does not fix the IR CFT

**[Proved; independently agent-checked.]** Let

```
H_delta(L) = -sum_j X_j X_(j+1) - (1+delta) sum_j Z_j,
delta>0,
h_delta = -XX - (1+delta)(ZI+IZ)/2.
```

Then `||h_delta-h_0||=delta`, and on an L-site periodic ring
`||H_delta(L)-H_0(L)||=L delta`; the latter follows directly from the
commuting Z operators and is attained on a fully polarized basis state.
For every finite M and every epsilon>0, choosing
`delta=epsilon/M` gives spectral approximation within epsilon for every
`L<=M`, by Weyl's eigenvalue inequality. This controls all eigenvalues,
not just the lowest gap at a selected size.

Nevertheless each fixed delta>0 is in the gapped paramagnetic phase:
the exact Ising dispersion is

```
E(k) = 2 sqrt(1+(1+delta)^2 -2(1+delta)cos k),
min_k E(k) = 2 delta > 0.
```

`2 delta` is the bulk quasiparticle mass; finite periodic spin-sector
constraints can alter the smallest allowed finite-ring excitation.
The thermodynamic model is gapped and has no positive infrared c.
At delta=0 the model has the compact Ising CFT, c=1/2.

Thus a statement with quantifiers
`for each finite target length and error, there exists a simulator`
does not itself imply `there exists one fixed simulator bond whose
L→infinity limit has the target CFT`. This is a counterexample to an
inference, not a no-go theorem for uniform, exact, or sufficiently
controlled critical simulation.

The relevant primary simulation results are audited in the source ledger.
The d=8 1D strongly universal family sacrifices translation invariance.
The fully TI 1D universal families vary simulator parameters and energy
scales with the finite target and accuracy. Their simulation theorems
are valuable inputs, but applying one to all finite cluster chains does
not supply a fixed bond, a uniform metric-preserving local encoding,
ground-sector selection or a compact-CFT transfer theorem.
