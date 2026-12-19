# Exactly when endpoint costs leave all the bits as spectators

**[Proved, fixed tape.]** For the [domain reader](README.md)
take $n\ge2$, $w,g>0$, with arbitrary scalar onsite
energies and real species masses at each path vertex.
Allow interactions with external systems only through
the two projectors onto species zero at the two ends.
At the level of this entire operator family there is
a simultaneous tensor factor of dimension $2^n$ on which
all operators are identity **if and only if**
$$
         w=g,\qquad m_j=0\quad(1\le j\le n-1).                     \tag{8}
$$
The endpoint masses themselves can be arbitrary. Thus
even dynamical wall spins coupled to the two indicated
costs cannot activate the bits at the massless equal-hop
point. A bulk species splitting, including the one in the
[Ising example](ISING.md), or unequal positive hops,
escapes this exact obstruction. Failure of the criterion
does not establish gaplessness or a central charge.

## Setup and the transfer matrix

Work in the prefix gauge. Write $d=2^n$ here only for
the dimension of the **tape data**. The physical alphabet
still has size four. On $n+1$ positions let $K$ have
diagonal $a_j I+m_j Z_c$, $j=0,\ldots,n$, and off-diagonal
blocks $E_j=-wI+g\Gamma_j$ as in
[the spectral recurrence](SPECTRUM.md). Let $L,R$ insert
the data at the first or last position in species zero.
The terminal gauge amounts to a fixed change of data
basis in $R$, immaterial to the claim. We seek a common
unitary identification of $K,LL^\dagger,RR^\dagger$ with
three operators on a $2(n+1)$-dimensional space tensored
with $I_d$.

The diagonal endpoint blocks of $G(z)=(z-K)^{-1}$ on
these insertions are scalar. The consecutive Schur
recursion from either side uses only a scalar and a vector
in $Z_c,\Gamma_i$. Sandwiching by species zero kills
every $\Gamma_i$ and replaces $Z_c$ by one. This holds
also after adding any scalar multiple of $RR^\dagger$
to $K$, which only changes the last scalar and mass.
Differentiating the left diagonal block in that multiple
at zero proves that
$$
 T(z)=L^\dagger G(z) R,\qquad T(z)T(z)^\dagger=\kappa(z) I_d
$$
for real $z$ in the resolvent. Hence the nonzero transfer
is a scaled orthogonal matrix in real bases. The question
is whether its direction can be fixed independently of
the energy.

A common tensor factor as specified requires $T(z)$ to
be a scalar function times **one fixed** unitary, since
each endpoint projector has rank one on the small factor.
Conversely suppose the direction is fixed. Change the
right data basis to absorb it. For every spectral
projector $P$ of $K$, the Gram matrix of $PL,PR$ is a
two-by-two matrix tensored with $I_d$, by taking residues
in the three resolvent blocks. Therefore their joint
range has a basis of copies of the data with both
insertion maps acting as columns tensored with identity.
Explicitly use the positive square root of the two-by-two
Gram matrix on its support to realize the same inner
products. Every full eigenspace dimension is divisible
by $d$ by the Clifford determinant argument in
[the path expansion](ISING.md#expansion-at-the-chosen-length).
Supply the unused orthogonal complement in whole copies
of $d$ as well. Taking the direct sum over the eigenvalues
gives the required simultaneous tensor factorization.
This equivalence permits arbitrary operators on the
external systems multiplying the two endpoint costs.

## Fixed direction at (8)

First set even the endpoint masses to zero. A path
from left to right in a moment of $K$ contributes,
apart from scalar factors, a product of
$p_i=(I-\Gamma_i)/2$ since $E_i=-2w p_i$.
Omit the diagonal steps. Repetitions of the same edge
contract by $p_i^2=p_i$. In the remaining edge sequence,
a local reversal has the form $i,j,i$ with $|i-j|=1$
and $p_i p_j p_i=p_i/2$ by anticommutation.
Successive contractions leave $1,2,\ldots,n$.
Thus all moments $L^\dagger K^r R$ are proportional
to the shortest one, which is nonzero by its identity
coefficient $(-w)^n$. The resolvent has fixed direction
by expansion at infinity. This proves the factorization
at zero mass. Any desired endpoint masses are obtained
by choosing the scalar onsite energies first and adding
multiples of the two endpoint projectors in this same
factorization.

## Detecting a change of direction

Use the independent Pauli words $I,\alpha_i\alpha_j$
for $i<j$ on the data. The shortest moment at power $n$
has coefficients $(-w)^n$ and $g^2(-w)^{n-2}$ on these
words. Each even subset of distinct edge generators
contributes the corresponding ordered Majorana product.
These products are linearly independent, for example
by their distinct sets of flipped bits.

At power $n+1$ exactly one diagonal step occurs. Divide
each coefficient by the corresponding shortest coefficient.
The identity ratio is $\sum_{k=0}^n(a_k+m_k)$.
The ratio for $i,j$ differs from this by
$-2\sum_{k=i}^{j-1}m_k$, since the spin has reversed
between those two edges. Consecutive pairs force every
interior mass to vanish.

Under this necessary condition the power $n+2$ terms
with two diagonal steps are proportional to the shortest
moment, since all interior steps have scalar diagonal
and the endpoint species is fixed. A path with one
backtrack instead replaces a single $E_i$ by $E_i^3$,
once per possible edge. The scalar coefficient in the
cube has ratio $w^2+3g^2$ to the original, while the
generator coefficient has ratio $3w^2+g^2$. Thus after
summing over backtracks the pair ratio differs from the
identity ratio by $4(w^2-g^2)$. This proves necessity
and finishes (8).

## Verification

Codex GPT-6, 2026-12-19. No independent review. Run
`python3 endpoints.py` with NumPy, under a second.
The [check](endpoints.py) compares integer moments of
the physical path through degree $2n+4$ and evaluates
three resolvents for $n=2,\ldots,5$ at three settings.
[Table](endpoints.txt). The last column also tests the
commutator of two relative rotations. The nonzero
examples there are numerical, separate from the theorem.
