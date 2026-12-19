# An exact momentum test for the three-state wall exchange

**[Proved, computer-assisted.]** Use either closed rectangle
of [the two-hop model](EXCHANGE.md) with the parameters and
leading limit there. Write $x+iy$ for the relative hop and
$0<\alpha<\beta<\pi$ for the two positive crossing angles.

* For **every rational pair** $(x,y)$ with $x\ne0$, for
  example $1+2i$, the three numbers $\alpha,\beta,2\pi$
  are rationally independent.
* At $x=0$ one always has $\alpha+\beta=\pi$. For rational
  $y$ this generates the only rational relation up to
  multiples, including at the simple hop $2i$.

Both conclusions extend to any real $x,y$ for which
$$
 f(z)=z^4-208z^2+400z+2116
$$
stays irreducible over $K=\mathbb Q(x,y)$. This includes
$[K:\mathbb Q]\le3$, as well as all pairs of rational
functions over $\mathbb Q$ of one transcendental parameter.
The statements concern the leading free momenta. There is
no assumption on arithmetic properties of $\mu$ or $t$.

## The exceptional line

In the open clusters computing the [fourth-order
return](MOVING.md#which-connected-intervals-are-needed),
multiply each spin by $Z$ to the power of the number of
walls on its left, using that configuration's positions.
The static Hamiltonian is unchanged, since the exponent
is constant in each gap. A hop gains precisely one $Z$
on the crossed spin, taking the relative hop to $-x-iy$.
In the original layout the transformation alternates whole
gap parities, so the first-neighbour coefficient $B$ changes
sign. Next, complex conjugation followed by $Z$ on alternate
ordered spins fixes the static Hamiltonian and takes the hop
to $x-iy$. The $B$ bilinear is fixed, since its two indices
are three spins apart and the $i$ also changes sign. Both
operations preserve the initial doublet spaces and the
resolvent rule. Thus $B$ is odd in $x$ and even in $y$.
The [nine-monomial expansion](EXCHANGE.md#fourth-order-polynomial)
now gives exactly
$$
       B=x(b_0+b_1(x^2+y^2)),\qquad b_0,b_1<0 ,
$$
where the two strict signs use the certified table.
In particular $B=0$ precisely on $x=0$.

## Field of the return coefficients

Let $e$ be the physical energy of a ground four-spin gap,
omitting the common wall price. On its even spin-parity
sector the characteristic polynomial of five times the
gap Hamiltonian is $f(z) f(-z)$. One can use the integer
matrix obtained by changing the basis phase to $i$ for
words with an odd number of 1s on the second and fourth
spins. The [exact check](conjugates.py) verifies this
factorization, irreducibility over $\mathbb Q$ and that
$5e$ and two other scaled energies near $-2.3934,4.6022$
are roots of $f$. Number the eight distinct levels starting
at zero. These three have indices $0,3,5$.

All five return coefficients belong to $K(5e)$. Indeed
the single-gap projection onto the doublet is rational in
the energy and the gap matrix, for instance by the residue
of the resolvent at its isolated pole. The repeated-layout
projection is a tensor power. Use the [cluster
formula](MOVING.md#certified-coefficients) before choosing
any doublet bases, tracing the compressed answer against
the physical ordered Majorana bilinears and dividing by
the logical dimension. Include the repeated-layout projection
in the inverse at zero displacement. These formulas use only
field operations in $K(5e,i)$, and the traces are real.
In particular no algebraic choice of normalized eigenvector
enters the field assertion.

Irreducibility over $K$ supplies embeddings fixing $K$
and taking $5e$ to each of the two other roots above.
Extend by fixing $i$. The projected traces transform to
exactly the same computations using the new doublet and
the new energy. This is an algebraic evaluation, with no
assertion that an excited doublet minimizes the physical
energy.

## Two different modulus tests

Use $R=4(DF-AC)$ and $m=A-C$. The [verified
inequalities](conjugates.txt) in both rectangles are

| image of the energy | test in that embedding |
|---|---|
| level 3 | $B^2<R<m^2$ |
| level 5 | $R<0$ |

For the calculation repeat the nine interpolations in the
[ground certificate](exchange.py) at each level. Bound
the inverse norm by $1/0.006$ in every solve. To verify
this bound [enumerate](validate_moves.py) all signed
sums of the positive path frequencies for each gap, adding
the gap energies for the displacement in question. At zero
displacement the one product of target doublets has shifted
eigenvalue one after adding its projection. All other shifted
eigenvalues have absolute value above $0.006$. The residual
argument uses only this absolute bound. Check both inequalities
by direct ball arithmetic on $64^2$ subrectangles per box.

Now $u=e^{i(\alpha+\beta)}$ and $v=e^{i(\alpha-\beta)}$
satisfy
$$
 (u+u^{-1})/2=2B^2/R-1,\qquad
 (v+v^{-1})/2=2m^2/R-1
$$
by [the determinant identities](EXCHANGE.md#crossings-and-generic-independence).
Extend the embeddings to these quadratic roots. At level 3
every image of $u$ lies on the unit circle and every image
of $v$ lies off it. Thus $u^a v^b=1$ for integers $a,b$
forces $b=0$. When $x\ne0$, $B$ is nonzero and stays
nonzero under the level-5 embedding. There the first
right-hand side is strictly below $-1$, forcing $a=0$ too.
An integer relation on the original angles gives such a
product by doubling. When $x=0$ one has $u=-1$ and
$v$ is still of infinite order, proving the second assertion.

## Some fields where the criterion is automatic

The degree-four field $E=\mathbb Q(5e)$ has no quadratic
subfield. Such a subfield would partition the four embeddings
into two pairs, invariant as a partition under the Galois
group. For roots $a,b,c,d$ paired accordingly, $ab+cd$
would be rational. The three such sums for $z^4+pz^2+qz+r$
satisfy
$$
       w^3-pw^2-4rw+4pr-q^2=0
$$
by expansion. Here this monic cubic has no root modulo 3.
Consequently for quadratic $K$, $[KE:E]=2$, giving
$[KE:K]=4$. For cubic $K$ this last degree follows from
coprimality. Finally, an irreducible polynomial over
$\mathbb Q$ stays irreducible in a rational function field
by Gauss's lemma, hence also over its subfields containing
$\mathbb Q$.

Codex GPT-6, 2026-12-19. No independent review.
Run `python3 conjugates.py` with [the same dependencies](requirements.txt).
Allow about one minute. [Certificate output](conjugates.txt).
