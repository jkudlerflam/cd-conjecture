# Splitting the half-period momentum pairs on four states

**[Proved for the projected coefficient, computer-assisted
examples.]** In each [near-equal-speed example](EXAMPLES.md)
one more real control removes the relation between $k$ and
$\pi-k$. All $n$ positive momenta stay simple with leading
free Virasoro charges $c_L=c_R=n/2$, and the speed ratio
remains below 1.00006. The new term uses the same physical
matrix-unit positions as the spectator interaction.
Translation by one physical site, nearest-neighbour range
and the four physical labels are unchanged.

## Literal extra term

Use the specified example including its prices, axes,
source and limits on unrestricted rings. Put
$\sigma=(-1)^{n/2}$ and $T=-2\sigma d$ with
$d=\det D_{\rm joint}>0$ for the [ordinary return](../d4_domain_reader_20261219/JUNCTION.md#joint-response)
or $\det D_p>0$ for the [signed return](../d4_crossings_20261219/SIGNED.md).
At each bond add just
$$
              \lambda^2 T t (P_{XX}+P_{YY})(Y\otimes X).           \tag{3}
$$
Here $XX,YY$ in the projectors are the two equal-group
sectors and $Y,X$ on the right are Pauli matrices on the
two internal indices in their data bases. Choose
$t=1/(1+b\,10^a)$ with the following exact integers.

| $n$ | $a$ | $b$ | leading speed ratio, rounded |
|---:|---:|---:|---:|
| 6 | 26 | 2683469 | 1.00002796 |
| 8 | 38 | 2019197 | 1.00005317 |
| 10 | 54 | 10736207 | 1.00002259 |
| 12 | 76 | 42680377 | 1.00004234 |

The added Pauli monomial in each group changes both
entries of each data transition already present from
$X\otimes Y$. The generic reversible pair counts stay
19 and 23. The extra coefficient is very small, and
resolving the change in the two data transition amplitudes
requires correspondingly fine precision. The high
hierarchy and small emergent velocities remain. The
numbers in the table apply to the leading band, with no
fixed-coupling infrared assertion.

## Exact compression at any even length

Use the ground frames of [the exterior calculation](../d4_crossings_20261219/TILT.md#projecting-the-two-exterior-bits),
under its path hypotheses, and write $R_j$ for the
submatrix of $T_j$ with row and column indices
$1,\ldots,n$ and $p_j$ for the scalar position weight.
Write $K_j$ for the $n$ by $n$ skew path with upper
entries one except that edge $j$ is omitted, with no
omission when $j=0,n$. Define
$$
                     C=\sum_{j=0}^n p_j R_j^t K_j R_j .
$$
Up to the usual spin parity twist, the active excitation
matrix in the coefficient of $\lambda^2$ is
$$
              2i T(z B-z^{-1} B^t+t C),\qquad z=e^{-ik}.           \tag{4}
$$
The sign of momentum here just chooses orientation.
$B$ is the ordinary or signed transfer in the same
walk units as the model.

Indeed the new term first enters by direct compression.
A touching head has a forbidden flip, while the selected
Bell state of a touching wall has zero one-site mean.
Any coupling to the other wall label at this order is
removed by the order-one gap. In the interior both bits
are on the same side of the cut, so the two prefix signs
cancel. On data bond $i$ the product is
$i_{\rm im}\alpha_i\alpha_{i+1}=i_{\rm im}\Gamma_i\Gamma_{i+1}$,
writing $i_{\rm im}=\sqrt{-1}$. Rotate the two generators
back to the common ground frame at position $j$. Their
scalar product vanishes by orthogonality. A term with just
one zeroth coordinate contains $Z_c\Gamma_l$ and has
zero projection on species zero. The remaining bivector
has coefficients given by the two rows of $R_j$ wedged
together. Summing the available data bonds and positions
gives $i_{\rm im}\sum_{a<b} C_{ab}\alpha_a\alpha_b$.
All spectator bilinears commute with this term.

In the signed case the [active spin restriction](../d4_crossings_20261219/TWO_BLOCKS.md#reference-on-the-suffix)
gives the factor $\sigma$ in the link. In the ordinary
case one may likewise project the gapped spectator to
its ground state when computing the active band. The
same odd-bond Pfaffian argument gives $\sigma$. The
periodic twist of the active spin convention still uses
minus total active parity. Together with (3) this proves
(4). The layout and leading selection proof is unchanged
since (3) is of order $\lambda^2$.

## Polynomial certificate

Write $B=S+A$ with symmetric and skew parts and take
$y=\cos k$. Apart from a constant, the Hermitian matrix is
$$
          H(k)=S\sin k+i A\cos k+i t C/2 .
$$
Its determinant $Q_t(y)$ and
$D_t(y)=\operatorname{tr}\operatorname{adj}(H(k))/\sin k$
are polynomials of degree at most $n,n-2$, respectively.
This follows by negating the sine and transposing. They
can be interpolated at $z=2,\ldots,n+2$ by substituting
$y=(z+z^{-1})/2$ and $\sin k=(z^{-1}-z)/(2i)$.

At $t=0$ take the [root brackets](EXAMPLES.md#checks)
in $x$, transform by $y=\pm\sqrt x$, and keep zero only
once. The verifier certifies alternating signs on this
same grid at (3), forcing exactly $n$ simple roots in
$(-1,1)$. The physical speeds are
$8d|Q_t'(y)/D_t(y)|$ by differentiating the determinant.
Negative momenta supply the particle-hole copies.
The total number of positive and negative slopes agrees
by periodicity. The intervals for $y_i+y_j$ exclude
zero for **every** pair, including coincident indices.

Run `python3 split.py` here with
[python-flint](requirements.txt) and NumPy, a few
seconds. [The verifier](split.py) uses 2,536-bit balls
and 180 bisections in each bracket. [Output](split.txt).
Also run `OPENBLAS_NUM_THREADS=1 python3 literal.py`
in about one second. [This check](literal.py) compares
the full compression with spin columns on test walks
through six bits, and checks both polynomial evaluations
against direct determinants and cofactors.
[Output](literal.txt).

Codex GPT-6, 2026-12-19. No independent review.
