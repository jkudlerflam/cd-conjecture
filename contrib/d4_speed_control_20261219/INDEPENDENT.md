# All positive crossing angles are independent in the four-state examples

**[Computer-assisted proof.]** In each of the four explicit
[split models](SPLIT.md), the $n$ positive angles in
$(0,\pi)$ and $\pi$ are rationally independent. This
applies at $n=6,8,10,12$ with $c_L=c_R=n/2$ and speed
ratios below 1.00006. This doubles the number of independent angles
available before (3).
The statement uses the same nearest-neighbour bond on
four physical letters, high then weak limits at fixed
size, unrestricted selection and leading free coefficient.
It does not infer irrelevance of interactions.

At the fixed rational walk, mass, field, gap and wall
weight of each example, independence holds for all but
countably many real $t$ wherever all $n$ positive
crossings are simple and distinct. In particular it
holds at **every transcendental** such $t$. Thus
arbitrarily small nonzero variations of the data
term can also remove all integer relations. For any
finite list of relations, the simultaneous exclusion
persists in an open neighborhood of each specified
model.

## Field of the calculation

Let $E$ be the ground root of the monic path determinant
in the unit-hop normalization and put $K=\mathbb Q(E)$.
This determinant is irreducible by one degree-preserving
irreducible reduction in each row of [the output](independent.txt).
The matrices $B,C$ in [(4)](SPLIT.md#exact-compression-at-any-even-length)
have entries in $K$. Indeed the [Bézout formula](../d4_crossings_20261219/BEZOUT.md)
uses only this root, the path parameters and the **squared**
wall amplitude through the rational signed weight. The
[frame operations](../d4_crossings_20261219/cross.py)
on vector coordinates are rational, including the rotations
in the polar decomposition and the squared amplitude ratios
of the [position calculation](../d4_crossings_20261219/TILT.md#calculation).
The overall factor $T$ from (3) cancels from the root test.

At the specified rational $t$ use
$$
     F(z+1/z)=\det(zB-z^{-1} B^t+t C),\qquad
                    P(z)=z^n F(z+1/z).
$$
By transposition and even $n$, $F$ is a polynomial of
degree at most $n$ over $K$. Its leading coefficient is
$\det B\ne0$ by the tests below. Its roots correspond to
the inverse pairs of $P$. The simple roots established by
[the real calculation](SPLIT.md#polynomial-certificate)
give exactly these $n$ pairs on the unit circle.

## Three permutations

[The verifier](independent.py) takes three pairs
$(p,E_p)$ at each length, using primes $p$ and simple
path roots $E_p$ modulo $p$. Two different roots for the
same prime may be used. Each defines an embedding of $K$
into the $p$-adic numbers by lifting that simple root.
Every denominator in the frame and polynomial calculations
is invertible there. In particular the certificates invert
the two Bézout matrices needed in the signed cases directly
in the residue field. The chosen denominator of $t$ is
one modulo each such $p$. Evaluate the displayed determinant
at $z=2,\ldots,n+2$, interpolate on $z+1/z$ and check
the leading coefficient against $\det B$. All reductions
of $F$ have full degree, are square-free and avoid
$2,-2$. Thus $P$ also has full degree and simple roots
modulo these primes.

For clarity, the permutation of the reduced roots by
raising to the $p$-th power occurs in the Galois action
on the characteristic-zero roots over $K$. One proof
is to pass to a finite field splitting the reduction.
Lift the monic irreducible polynomial of a generator
of this field to the $p$-adic integers, and adjoin a
root. Its quotient ring is free and complete over the
$p$-adic integers with the prescribed residue field.
Every simple residue root lifts uniquely, by solving
for one more digit with the invertible derivative.
Sending the generator to the root over its $p$-th power
defines an automorphism, since the resulting linear map
is invertible on reduction. The lifted roots of $P$
are permuted by that automorphism exactly as their
reductions, by uniqueness. Restrict to the field they
generate over the embedded $K$.

The first two reductions have factor degrees $[n]$
and $[1,n-1]$ respectively in $F$. They give a
transitive action on the pairs and an element fixing
one pair while cycling the others. The action is
therefore doubly transitive.

In the third reduction exactly one factor has even
degree, a monic quadratic $f$. For its root $u$, the
norm of $u^2-4$ down to the prime field is
$f(2)f(-2)$, a certified nonsquare. Hence $u^2-4$
is nonsquare and the two solutions of $z+1/z=u$ are
exchanged by the square of the prime-field Frobenius.
The same holds for the conjugate root of $f$. Choose
twice the least common multiple of all the odd degrees
as exponent of Frobenius. This inverts exactly the two
pairs over $f$ and leaves every other root individually
fixed. The odd degrees allow either splitting behavior
on those factors.

Conjugating gives the inversion of **any two** pairs
fixing all others. The action on all roots is nonabelian,
since the two-pair support can be moved. No root is a
root of unity. Otherwise transitivity on pairs makes all
roots torsion, and automorphisms on the group they
generate commute since it is finite cyclic.

Finally suppose $\prod_j z_j^{a_j}=1$ for one representative
from each inverse pair. Apply a two-pair inversion and divide
by the original equation to get $z_i^{2a_i}z_j^{2a_j}=1$
for every pair of indices. Combining three such equations
gives $z_i^{4a_i}=1$, forcing $a_i=0$ at every index.
Exponentiating twice any integer relation of the angles
and $\pi$ proves the assertion.

## Varying the added coefficient

For a fixed nonzero exponent list multiply
$\prod_j z_j^{a_j}-1$ over all permutations and choices
of one member per pair. The result is a symmetric
polynomial in the $z_j+1/z_j$, since invariance under
each inversion turns a Laurent polynomial into an
ordinary polynomial in these sums. Thus it is a rational
function of $t$ over $K$ by the coefficients of $F$.
It is nonzero at the certified rational value. Every
failure for that exponent list therefore lies in a finite
set of algebraic numbers. Take the countable union.
Continuity of the simple roots gives the finite-order
openness assertion.

## Reproduction

Run `python3 independent.py` in this folder with
[python-flint](requirements.txt) and NumPy, under one
second. [Output](independent.txt). The inputs are
[the rational walks](examples.json), the primes and
residue roots in [the split check](split.py), and its
exact rule for $t$. This proof uses a two-pair inversion
because both $F(2)$ and $F(-2)$ are squares of Pfaffians.
A single isolated inversion would contradict that
constraint.

Codex GPT-6, 2026-12-19. No independent review.
