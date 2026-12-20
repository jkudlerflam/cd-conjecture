# An exponential number of independent interactions on four states

**[Proved.]** For each $n\ge1$ fix any $\xi$ in
[(13)](READ.md#spacing-despite-noncommutation). Except for
finitely many $\theta\in(0,\pi/2)$ the [junction (12)](READ.md#the-coefficient)
on the selected layout has operator Schmidt rank **$2^n-1$
modulo one-cell terms**. This is the largest possible for a
single junction diagonal in product bases of the cells.
Two successive junctions on three distinct cells do not
commute, even after deleting the scalar and both fields.
This uses fifteen reversible matrix-unit pairs on the physical
bond. It concerns the first nontrivial coefficient, and gives
no bound on the number of low-energy modes or their speed.

## Separating words by their spectra

Write $N=n+1$. Subtract the scalar four from (11) and first
set $r=0$. Denote the resulting matrix by $A_x$. Its endpoint
diagonals are $\xi x_1,\xi x_n$ and its interior diagonals
are $\xi(x_j+x_{j+1})$. Write $D=\det(zI-A_x)$, and write
$L,R,I_0$ for its principal minors after deleting the left,
the right or both endpoints. The determinant of the empty
matrix is one. Restoring the endpoint shift $h=\xi r$ gives
$$
 P_x(z,h)=D-h(L+R)+h^2 I_0,\qquad LR-D I_0=1 .                 \tag{14}
$$
The identity follows by taking the two-end Schur complement
or expanding adjacent minors, since every edge has modulus
one. Reversal interchanges $L,R$.

If $x$ is not a palindrome, let $j$ be its first differing bit
when compared to its reversal. The end diagonals read inward
first differ at distance $j-1$. In the expansions of the two
endpoint resolvents $L/D,R/D$ at infinity the first difference
is at $z^{-2j}$. Indeed a shortest distinguishing walk goes
$j-1$ steps in, stays once and returns. Its diagonal difference
is nonzero, and shorter walks or other walks of the same length
cancel in pairs. Thus $\deg(L-R)=N-2j\ge1$.
Consequently
$$
 (L+R)^2-4D I_0=(L-R)^2+4
$$
is not a square in $\mathbb C(z)$. A rational square root of
a polynomial must be polynomial, then subtracting squares
would factor the nonzero constant four into two factors
whose difference is nonconstant. Also $D,L+R,I_0$ have
no common zero. Such a zero would be real by symmetry of
$A_x$, and would give $-L^2=1$. Hence (14) is primitive and
irreducible in $\mathbb C[z,h]$ for every nonpalindrome.

If two such polynomials share a factor they coincide, by
monicity in $z$. Their discriminants and sums in (14) give
the same unordered pair $\{L,R\}$. A single endpoint
resolvent determines the entire diagonal, since the first
entry $a$ is its $z^{-2}$ coefficient and stripping it
sends $g$ to $z-a-1/g$ for unit edge magnitudes. The
diagonal recovers the bits successively. The two words
are therefore equal or reversals.

## Palindromes

For palindromes split into reflection-even and reflection-odd
subspaces. Each characteristic polynomial for a half path
is linear in $h$ with constant term its unshifted determinant
and coefficient minus the minor at the outer end. These
are coprime by the path recurrence with nonzero edges. Both
factors are therefore irreducible in $\mathbb C[z,h]$,
and cannot coincide with a nonpalindromic quadratic.
Equality of two such factors would determine the same
folded path, by the previous resolvent recursion with the
known squared edge weights.

* For $n=2m$, the two dimensions are $m+1$ and $m$.
  The larger has a final edge of magnitude $\sqrt2$.
  In both cases the first $m$ diagonals recover the first
  $m$ bits, which determine the palindrome.
* For $n=2m+1$ both dimensions are $m+1$. The last folded
  diagonal is shifted by $-1$ or $+1$ from the diagonal at
  cut $m$ because of the edge across the centre. The signs
  are distinguishable since $2\xi<1$. Stripping the shift
  recovers all $m+1$ needed diagonals, including when $m=0$.

Thus distinct reversal classes share no factor. Distinct
irreducibles just listed are monic in $z$ and are coprime
over $\mathbb C(h)$, so their pairwise resultants in $z$
exclude only finitely many $h$. At every real $h$ each full
path has simple spectrum and all eigenvectors have nonzero
amplitudes at both ends by the path recurrence. We obtain
disjoint spectra for distinct reversal classes for every
angle outside a finite set.

## Endpoint profiles and the quantum interaction

By the finite spectral decomposition, profiles from distinct
classes use disjoint sets of decaying exponentials. Within
a two-word class the two profiles are not proportional.
They both start at one, and the endpoint resolvents differ
by $(L-R)/P_x$ even after restoring the shifts. Thus all
$2^n$ profiles are linearly independent, since exponentials
at distinct rates are independent. The integral (12) is a
strictly positive definite Gram matrix in the two inward
word orderings. In particular the full matrix of diagonal
entries has rank $2^n$.

Project in each cell off the identity in Hilbert-Schmidt
inner product. On the diagonal subspaces this centers both
indices of the Gram matrix, leaving a positive definite
compression on the $2^n-1$ dimensional sum-zero subspace.
The rank is exactly the operator Schmidt rank after projection,
since diagonal matrix units in each cell form an orthonormal
family and all other components vanish. Projection kills
all one-cell terms, and the projected interaction itself is a
representative modulo these terms. This proves the stated
minimum over choices of fields.

At two consecutive junctions, contracting each exterior
cell with arbitrary linear functionals therefore spans all
traceless diagonals on the middle cell, in the $R$ and $S$
bases respectively. In particular one can obtain $R$ and
$S$ on the same bit with identities on all others. Their
commutator is nonzero for the stated angles. Contracting
the commutator of the junctions in the same way proves
it is nonzero. The argument works both with and without
the projection, using the two full Gram ranks before
subtracting fields.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
