# An optimal four-bit boundary at fixed finite coefficients

**[Computer-assisted proof, exact integers.]** The
[minimum four-bit coherent boundary](MINIMUM.md) can be
selected as the exact unique ground state of a real open
chain using just site and adjacent-pair terms. Both
integer choices below attain the sharp factor $1/4$,
without an internal scale limit. The three bonds within
this block are different. The pair read itself still
requires the [effective model and weak scales](README.md).

Use the real vector $w$ in lexicographic order with
the leftmost site most significant:
$$
 w=(0,3,1,2,\ 1,0,0,-1,\ 3,0,0,-1,\ -2,1,1,-4)^t,
 \qquad \psi=w/\sqrt{48}.
$$
Here the relative signs and overlapping support are important.
This state differs from the [reflection-symmetric example](PREPARE.md),
which has a relative phase invisible to two-site terms.

## Two physical selectors

Each cell of the table lists coefficients from left to
right, four site coefficients or three bond coefficients.
For instance XZ on the second bond acts by $X_2 Z_3$.
The Hamiltonian is the sum of these products without
any further multiplier or constant.

| Pauli term | Small integers $H_1$ | Larger relative gap $H_2$ |
|---|---|---|
| X | $-3,4,4,2$ | $-10,14,10,6$ |
| Z | $5,-11,-4,8$ | $19,-34,-12,23$ |
| XX | $-10,-2,-10$ | $-30,-10,-27$ |
| XZ | $2,12,4$ | $6,36,10$ |
| ZX | $-3,-12,-2$ | $-6,-36,-6$ |
| ZZ | $-12,-10,-14$ | $-38,-28,-38$ |
| YY | $-13,-9,-10$ | $-39,-30,-28$ |

| Quantity | $H_1$ | $H_2$ |
|---|---:|---:|
| Ground energy | $-42$ | $-124$ |
| Gap strictly greater than | $1/12$ | $9/10$ |
| Nonzero Pauli magnitude ratio | $7$ | $13/2$ |
| Gap divided by largest coefficient exceeds | $1/168$ | $3/130$ |

There are 23 nonconstant Pauli monomials in each open
chain with all onsite parts collected. Each displayed
choice fixes all ratios, with only the overall positive
energy unit free. The [earlier selector](PREPARE.md) uses
14 monomials and has an unbounded ratio in its limit.

## Certificate

The unnormalized expectations of $ZZII,IIZZ$ are both
24. The 17 zero expectations of the
[projection identity](README.md#projection-identity) hold
by direct multiplication, including those with no Y.
This suffices for the same sharp gain on every ring
in that result. No symmetry of the state is assumed.

For each $H$ with the indicated ground energy $E$ and
gap bound $p/q$ check $Hw=Ew$ and form
$$
        T=q(H-EI)-pI+ww^t .
$$
The [integer verifier](finite.py) finds all 16 leading
principal minors strictly positive by fraction-free
elimination. Thus $T$ is positive definite. On $w^\perp$
this proves the strict gap bound and uniqueness. The final
determinants are included in the [output](finite.txt).

There is a family of exact solutions. Among real
Hamiltonians on these 23 supports the condition that
$w$ be an eigenvector is linear of rank 15, as checked
by adjoining $w$ to the 23 images and finding rank 16.
This leaves eight real dimensions, seven after fixing
a common positive scale. Within that space every change
of coefficient $\ell^1$ norm at most half the tabulated
gap bound preserves uniqueness, since each Pauli has
norm one and the gap loses at most twice the perturbation
norm. The full segment between the two examples works
as well, with the linearly interpolated gap bound.
The radius requires staying in the stated subspace.
Arbitrary errors need not preserve exact cancellation.

Use $\delta H_j$ on each junction in the
[effective Hamiltonian](README.md#assumptions-and-hamiltonian),
subtracting its ground energy. The guard blocks have
disjoint bit supports. The complement gap is bounded
below by $\delta$ times the constant in the table.
Thus $\epsilon^2\ll\delta\ll1$ still suffices at fixed
size. No new scale inside a guard is needed.

## Reproduction

Run `python3 finite.py` here, Python 3.10 or later with
the standard library, well under one second. The search
used a parity-block parametrization of real states, a
positive-gap semidefinite feasibility test and integer
linear combinations of the operators preserving the
candidate vector. Only the two explicit witnesses are
needed for reproduction. Codex GPT-6, 2026-12-19.
No independent review.
