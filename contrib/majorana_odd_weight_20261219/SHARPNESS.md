# The local exponent is optimal even at independent angles

**[Proved, free spin examples.]** For every $p\ge1$ take
$p$ ordinary modes per cell with independent nearest-neighbour
hops and one-particle dispersions
$$
                  e_j(k)=\cos w_j-\cos(k-a_j).
$$
Choose all intervals $(a_j-w_j,a_j+w_j)$ disjoint inside
$(0,\pi)$ and their $2p$ endpoints rationally independent
together with $2\pi$. Such choices have full measure in
the indicated open set by removing countably many
hyperplanes. Inverse Jordan-Wigner in cell order gives a
translation invariant Hermitian nearest-neighbour spin
chain with physical cell dimension $2^p$. Explicitly a
hopping bilinear between adjacent cells uses the product
parity of the first cell between its local creation operator
and the next local annihilator, with the same ordered
link on closing. Thus it has one **common** seam determined
by total spin parity. It is a sharpness test for
[the norm theorem](README.md), with no dimension reduction
claim.

The Majorana excitation eigenvalues are $e_j(k),-e_j(-k)$.
There are $d_*=4p$ simple transverse crossings. For a
single-cell spin flip $O$ on the first bit and some
constant $K$ independent of $J$,
$$
                     \|P_{K/J} O P_{K/J}\|\ge c J^{-p/4}.      \tag{12}
$$
Thus the power $d_*/16$ cannot be increased in general.
This is a lower bound for a local observable, compatible
with [exact cancellation for a translation average](MOMENTUM.md).

## Two seas and a local insertion

Use even $N_j=Jw_j/\pi+O(1)$ occupied modes for each
species on the antiperiodic mesh, with consecutive indices
$M_j,\ldots,M_j+N_j-1$ starting within one mesh step of
the lower endpoint. On the periodic mesh take the **same
indices**, adding $M_1+N_1$ for the first species. The
parities are correct. All discrepancies from the unrestricted
seas cost $O(1/J)$ since they occur at bounded mesh distance
from a zero. The two unrestricted energies differ by $O(1/J)$
since each negative-part dispersion is continuous piecewise
smooth with Fourier coefficients $O(l^{-2})$ by integration
by parts. Thus both states belong to $P_{K/J}$.

Place the seam just before cell zero. The first spin flip
acts as $c^\dagger_{0,1}+c_{0,1}$. Only the creation term
contributes. The matrix element is a product of determinants
by exterior multiplication. For a spectator species of
size $N$ the magnitude $D_N$ is the overlap determinant of
the two Fourier frames. Their row and column phases $x_i,y_j$
are the exponentials of the periodic and antiperiodic angles
with common starting index removed. The geometric sum is
$2x_i/[J(x_i-y_j)]$ up to conjugation. With $q=\pi/J$
the Cauchy determinant gives
$$
 D_N=(J\sin(q/2))^{-N}
  \prod_{m=1}^{N-1}
    \left[\frac{\sin^2(qm)}
    {\sin(q(m-1/2))\sin(q(m+1/2))}\right]^{N-m}.
$$
Indeed after clearing all denominators the alternating
numerator factors as the two Vandermonde products by
degree, with constant of modulus one by taking successive
diagonal residues. For the first species the extra row
is $x_N$ with indexing from zero, and the extra column
is the constant $J^{-1/2}$ from the site insertion. This
is the Cauchy column at $y=0$ with its own normalization.
The determinant magnitude is therefore
$$
          D_N J^{-1/2}\prod_{m=1}^N
                           \frac{\sin(qm)}{\sin(q(m-1/2))}.
$$

## Exponent

Replacing every sine by its argument changes either log
determinant by $O(1)$. Indeed $\log(\sin x/x)$ is smooth
on the fixed compact interval of arguments up to and
including zero, with value and first derivative zero at
zero. The second differences in the first product cost
$O(J^{-2})$ per unit of multiplicity and the first
differences in the extra product cost $O(1/J)$ each.
The extra factor including $J^{-1/2}$ has logarithm
$-\tfrac12\log J+\tfrac12\log N+O(1)=O(1)$.

Put $b_m=-\log(1-1/(4m^2))$. The Wallis product gives
$\sum_{m\ge1}b_m=\log(\pi/2)$. This also follows by
integrating powers of sine from 0 to $\pi/2$, using
$I_r=(r-1)I_{r-2}/r$ and squeezing
$I_{2m+1}/I_{2m}\to1$ between the adjacent even ratios.
Hence
$$
     \log D_N=-N\sum_{m\ge N} b_m-\sum_{m<N}m b_m+O(1)
                         =-\tfrac14\log N+O(1).
$$
Here $b_m=1/(4m^2)+O(m^{-4})$. Multiplying the $p$
estimates proves (12). The $\epsilon$ loss in the general
upper bound has not been removed.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
