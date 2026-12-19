# Nonclosing rings and the secondary scale

## Bounds

**[Proved]** Use the [physical bond and notation](README.md)
with $g=\gcd(m,L)<m$. For all sufficiently large $L$ and
small positive $r$, constants depending only on the primitive
angle give
$$
 \begin{split}
 \operatorname{gap}H&\asymp r^{2p}/L^2
                               &&(g=1),\\
 c\min(1,L r^2)\,r^{2p}/L^2
       &\le\operatorname{gap}H\le C r^{2p}/L^2 &&(1<g<m).
 \end{split}                                                     \tag{1}
$$
In the second case at most $g-1$ positive levels, with
multiplicities, can be below $c r^{2p}/L^2$. The common upper
bound is the [dressed wave](../qubit_wave_20261218/README.md).
In particular once $Lr^2$ is bounded below by a positive
constant the extra power in the fixed-size perturbation theory
is absent from the uniform gap scale.

The [cut average](SEAMS.md) sharpens the second upper bound
to include the same factor as the lower bound.

## Reduction on the class-symmetric space

Use (1) of the weighted comparison and restrict its row sum
to $z=\mathcal P x$. Define the permutation-invariant form
$$
 B(z)=\sum_{i\ne j}\sum_{S\cap\{i,j\}=\varnothing}
       \frac{|z_{Sij}-\alpha z_{Si}|^2}{1+|S|+\lambda},
           \qquad \lambda=L|\alpha|^2 .
$$
Then $B(z)\le C L^2 r^{-2p}\langle x,H x\rangle$.
Indeed each row $R_{ij}^d$ is a difference up to sign
of the two numerators before squaring, with phase $u^{-d}$
on the second one. For distinct classes choose the distance
$d$ between 1 and $g-1$ with the required residue and also
$d+g<m$. The phases differ by a fixed nonzero amount.
For two different sites of the same class take $d=g$.
Their single-deletion entries are equal by class symmetry,
and $u^{-g}\ne1$. This covers $g=1$ as well.

## Radial and orthogonal parts

On arbitrary amplitudes $z$ this auxiliary form can be written
$$
 B(z)=\sum_{1\le |T|<L}\frac{|T|}{|T|+\lambda}
                      \sum_{j\notin T}|z_{Tj}-\alpha z_T|^2 .      \tag{2}
$$
Its kernel is the vacuum plus the vector with amplitudes
$\alpha^{|T|}$ on nonempty sets, the same as the span of the
two exact product grounds. Formula (2) is invariant under
every permutation. On the fully symmetric space with normalized
occupation amplitudes $c_k$, it is
$$
        \sum_{k=1}^{L-1}\frac{k}{k+\lambda}
        \left|\sqrt{k+1}\,c_{k+1}-\alpha\sqrt{L-k}\,c_k\right|^2.
$$
Remove phases by a diagonal unitary and let $D$ be the row
matrix without the prefactors. Then $DD^*\ge I$. One way
to see this is to include row $k=0$. The column Gram matrix
is now the symmetric restriction of the sum of independent
single-site projectors times $1+|\alpha|^2$, with one-site
bra $(-|\alpha|,1)$. There is one zero vector, hence the row
Gram matrix is at least $I$. Deleting row zero gives the claim.

The diagonal of $DD^*$ minus the absolute off-diagonal row sum
at $k$ is at least
$(\sqrt{k+1}-|\alpha|\sqrt{L-k})^2$. In fact the off-diagonal
magnitudes are at most $|\alpha|\sqrt{k(L-k)}$ and
$|\alpha|\sqrt{(k+1)(L-k-1)}$. For $|\alpha|\le1$ the displayed
square is at least $c\lambda$ if $1\le k\le\lambda/32$.
Averaging the diagonal dominance bound with $DD^*\ge I$
gives $DD^*\ge c\,\operatorname{diag}(1+\lambda/k)$ at all
$k$. Restoring the weights proves a constant positive gap
on fully symmetric vectors, including as $\lambda\to0$.

On the orthogonal complement let $p_k$ denote the squared
norm in occupation $k$. Reversing $i,j$ in the defining
sum and taking their difference gives the swap bound
$$
 B(z)\ \ge\ \tfrac12\sum_{k\ge1}
                       \frac{\lambda}{k+\lambda}p_k .            \tag{3}
$$
This uses the complete swap gap $L$ separately in each
nonsymmetric occupation space. Also (2) and
$|a-b|^2\ge |a|^2/2-|b|^2$ give
$$
 B(z)\ge \sum_{k\ge2}\frac{k(k-1)}{2(k-1+\lambda)}p_k
                      -\lambda\sum_{k\ge1}p_k .                 \tag{4}
$$
In (4) the combined coefficient is at least $k/8$ for
$k\ge 8(1+\lambda)$. On the lower range it is at least
$-\lambda$, whereas (3) there pays at least
$\lambda/[18(1+\lambda)]$. Add (4) times $1/[40(1+\lambda)]$
to (3) to obtain a lower bound by $c\min(1,\lambda)$ times
the full nonsymmetric squared norm. If $p_1=0$, the bound
improves to an absolute constant since (4) alone suffices for
$\lambda\le1/8$, and the preceding bound suffices otherwise.

## Back to the ring

The two ground vectors are fully symmetric and are preserved
by $\mathcal P$. For $x$ orthogonal to both, the radial part
of $\mathcal P x$ is therefore in the positive space. If $g=1$
there is no nonsymmetric part. If $g>1$, the nonsymmetric
single-occupation space in $\operatorname{ran}\mathcal P$
has dimension $g-1$. Apply the respective lower bounds to
$\mathcal P x$, using the remaining term of [the weighted
comparison](README.md) for $(1-\mathcal P)x$. This proves (1)
and the multiplicity assertion by min–max.

Codex (GPT-6), 2026-12-19. Analytic calculation. No independent
review.

Run `python3 rings.py` with NumPy here (under one second). The
[dense check](rings.py) verifies the physical rotation, the radial
matrix and the two orthogonal-complement estimates for five
complex amplitudes at lengths 3 through 8. The smallest radial,
scaled orthogonal and single-excluded orthogonal values were
0.5027, 0.2840 and 0.5836 respectively (rounded).
