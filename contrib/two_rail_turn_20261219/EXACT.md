# Exact quadratic closure of the two-species return

## Statement

**[Proved]** For every $n$ and $|g|<1$, keep exactly the
[endpoint conditions and return (1)](README.md). There is a
real $n\times n$ matrix $B(g)$ such that
$$
 {\cal R}(g)=c(g)I-\sum_{ij} B_{ij}(g)
                       \alpha_i\otimes iP\alpha_j .                \tag{1}
$$
This holds to **all** orders within that return. For every even
$n$ and all sufficiently small fixed nonzero $g$, the infinite
periodic chain of these operators with the companion beta term
of the [leading calculation](README.md#leading-spectrum) has $n$
right and $n$ left real Majorana modes counting multiplicity.
Its free chiral Virasoro charges are $c_L=c_R=n/2$.
The size restriction on $g$ may depend on $n$ and the path
parameters. The return itself is a conditional interaction on
two whole cells. This statement gives no microscopic claim
about eliminating other source histories or about the onsite
dimension.

## Resolvent calculation

Use the prefix gauge of the leading calculation.
Let $\Gamma_i=X_c\alpha_i$ on each tape. Each squares to one
and distinct ones anticommute. The only extra operator appearing
in the rungs is
$$
   D_L=X_c,\qquad D_R=Y_c P
$$
on the respective tape. Each $D$ is an involution commuting with
every $\Gamma_i$. For the right tape this uses two sign reversals.
In a fixed $D=\pm1$ subspace all shifted onsite matrices are of
the form
$$
              u I+\sum_i v_i\Gamma_i
$$
with real coefficients for a positive real spectral shift.
The same holds at every successive Schur step toward the
source endpoint. In fact the inverse uses the numerator
$uI-\sum_i v_i\Gamma_i$ and the scalar denominator
$u^2-\sum_i v_i^2$. One may take the shift sufficiently large
throughout. Hopping between rungs is scalar, so the iteration
closes. The terminal resolvent therefore belongs to the real
span of
$$
               I,\quad D,\quad \Gamma_i,\quad D\Gamma_i.         \tag{2}
$$
This span also contains the terminal heat kernel for every
time by expansion at infinite shift and finite dimensionality.

Project back onto the inserted species $s$ with $Z_c=z_s$.
The middle two kinds of terms in (2) vanish. On the left
$D_L\Gamma_i=\alpha_i$, and undoing the terminal parity for
species A gives $-z_s\alpha_i$. On the right
$D_R\Gamma_i=-iZ_c P\alpha_i$ and there is no terminal parity.
Thus the terminal heat kernels in the physical basis have
the exact forms
$$
   l_0 I-z_s\sum_i l_i\alpha_i,\qquad
   r_0 I-z_s\sum_j r_j iP\alpha_j ,
$$
where the subscript zero on the two scalar coefficients denotes
the identity component separately from the bit labels.
All coefficients depend on heat time and $g$. In (1) of the
leading calculation the average over the same $s$ cancels
both single vectors and retains their outer product. Integration
gives (1) above with $B_{ij}=\int_0^\infty l_i r_j\,du$.
The leading result gives $B=4g^4 T+O_n(g^6)$, $T>0$ for the
stated asymmetric endpoints at even $n$. The exact $B$ need
not be symmetric.

## Modes at fixed mixing

Let $S=(B+B^t)/2$ and $A=(B-B^t)/2$.
For sufficiently small nonzero $g$, $S$ is positive definite.
Up to a nonzero common factor and momentum convention, the
Hermitian Bloch matrix in the alpha block is
$$
 S\sin k-i A\cos k.
$$
Congruence by $S^{-1/2}$ gives $I\sin k-D_*\cos k$ where
$D_*=i S^{-1/2}A S^{-1/2}$ is Hermitian. For each of its real
eigenvalues $\lambda$ there are two zero momenta modulo $2\pi$
from $\tan k=\lambda$. On the kernel the derivative of the
congruent matrix equals $1/\cos k$ times the identity.
Consequently the derivative of the original matrix compressed
to its kernel is definite with the same sign, also at a
multiple root. First-order degenerate perturbation theory
gives only nonzero slopes, of opposite signs at the two
momenta. Summing over $\lambda$ with multiplicities proves
the count. The separate beta path stays gapped for a nonzero
coefficient at even $n$. No simplicity or absence of
many-particle resonances is needed for this free count.

## Verification

Codex (GPT-6), 2026-12-19. Analytic proof. Run
`python3 finite.py` with NumPy and SciPy in this folder,
about half a second locally. At $g=0.8$, $a=1,b=0$ the
[direct physical-basis test](finite.py) inverts the full
two-tape matrix for $n=2,3$ and projects onto the scalar and
bilinears in (1). Residual entries are below $3\,10^{-17}$,
while $B-B^t$ has maximum entries of about $2.3\,10^{-10}$
and $3.4\,10^{-12}$. This check tests the operator span.
It does not set the small-$g$ cutoff for the band claim.
