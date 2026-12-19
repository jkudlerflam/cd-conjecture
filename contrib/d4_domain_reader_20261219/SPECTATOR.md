# One local term gaps the residual tape Majoranas

**[Proved, first-order splitting in the domain model.]**
For each even $n\ge2$ the [spectator obstruction](SWEEP.md)
can be removed at the level of the first perturbation on
the $2^n$ path ground states. A single nearest-neighbour
Pauli product, used in both groups, gaps the $n$ spectator
Majoranas and leaves exactly $2^{n/2}$ states per tape.
The gap in this coefficient is at least
$$
                    \frac{2w}{n(|m|+w)} .                          \tag{11}
$$
The result holds for all $w,g>0$ and a uniform species
mass $m$ on a length-$n$ path. At equal hops and nonzero
mass or generic parameters the remaining states retain
the even data algebra of the endpoint response. This
step does not produce intercell dispersion for them.

## Literal choice

In [the two-state wall](CONTACT.md) set the virtual swap
strength to zero. Keep the XY test, and take the YX test
to be $P_{YX}(I+\sigma_x\otimes\sigma_y)/2$.
Here $\sigma_x,\sigma_y$ denote the usual Pauli matrices
on the physical bit within each group. Thus the two wall
states are $Y_{+x}X_{-y}$ and $Y_{-x}X_{+y}$ with opposite
eigenvalue signs on the two displayed axes. The neighboring
tests still anticommute in their Pauli parts. Use the
[original price and walks](README.md), allowing the
uniform species term $m Z_c$ on XY. The proof of the path
table uses only the ban on short runs. It avoids the
wall sites, so this change does not modify the walks.

Add the translated bond
$$
       -\epsilon(P_{XX}+P_{YY})(\sigma_x\otimes\sigma_y),
                  \qquad \epsilon>0 .                            \tag{12}
$$
This introduces four reversible matrix-unit pairs, all
of modulus $\epsilon$, and one real control. The wall
test has two reversible pairs of modulus $U/2$ instead
of the one Bell exchange in the [original bond](README.md).
Its ratio $U/(2\epsilon)$ to the new entries survives
common scaling, telescoping gradients and a constant.
First take the high limit $U\to\infty$, then
$\epsilon\downarrow0$ at fixed ring length.

The states of the walls themselves are separate factors.
They can be kept, or fixed by any positive order-one
price on the second allowed YX state. The unrestricted
selection statement for the path reduction applies,
for example, at any even target $n$ in
[the open windows](SPECTRUM.md#explicit-open-windows)
with the left side of (4) increased by $|m|$. Indeed
the additional row bound per cell is just $|m|$.
The comparison includes uniform group sectors, before
the $\epsilon$ limit.

## First projection

An edge of (12) meeting the first site of a boundary
object acts there by $\sigma_y$, and one meeting its
last site by $\sigma_x$. Each of these single-site
operators has zero compression. This follows on XY from
the opposite Z labels and on YX from the complementary
axes chosen above. It also excludes unwanted terms
between two neighboring objects.

Thus (12) acts just on consecutive data, excluding
the edge across the current head. The prefix sign
gauge leaves every present product invariant, since
both its bits lie on the same side. With
$\beta_i=Z_{<i}Y_i$, $B_i=Z_c\beta_i$, the coefficient
on the path is therefore
$$
            \sum_{i=1}^{n-1}
             (I-|i\rangle\langle i|)\,i_{\rm im} B_i B_{i+1},     \tag{13}
$$
where $i_{\rm im}=\sqrt{-1}$, the ket is the position
and $i_{\rm im}\beta_i\beta_{i+1}=-X_iY_{i+1}$.

Every $B_i$ commutes with the unperturbed path, since
both spin and data factors anticommute with their
respective factors in $\Gamma_j$. Write $P_0$ for the
path ground projection. The compression of each
position projector is $p_i P_0$ for numbers $p_i\ge0$
summing to one over $0,\ldots,n$. Indeed a perturbation
of a single scalar diagonal preserves the divisibility
of level multiplicities by $2^n$, by the scalar-vector
determinant recursion. The gapped $2^n$-dimensional
ground level therefore moves as one. Taking its first
derivative proves the assertion. This replaces the
weights in (13) by $d_i=1-p_i$ on $P_0$.

## Gap and multiplicity

Let $S$ multiply a path vertex $j$ by $(-1)^j$. It
anticommutes with all hops. In any ground state of
price-free energy $E$,
$E\langle S\rangle=m\langle S Z_c\rangle$.
A fixed species of favorable sign with a sine orbital
gives $E\le-|m|-2w\cos(\pi/(n+2))\le-|m|-w$.
In particular both position parities have total weight
at least $w/(2(|m|+w))$, and
$$
      \prod_{i\ \rm odd}d_i\ge 1-\sum_{i\ \rm odd}p_i
                     \ge \frac{w}{2(|m|+w)}=:q>0 .
$$

Put the odd vertices of the Majorana chain before the
even ones. Its real skew coupling matrix has square
off-diagonal block of size $n/2$, lower bidiagonal with
diagonal $d_1,d_3,\ldots$ and subdiagonal
$-d_2,-d_4,\ldots$. Every entry of its inverse is bounded
by $1/q$ since it is a product of even weights divided
by a subproduct of odd weights. Its norm is at most
$n/(2q)$. The smallest singular value is at least $2q/n$.
Orthogonal reduction of the Majoranas gives commuting
two-mode terms with coefficients the singular values.
Their signs can be chosen independently, with identical
multiplicity by flips with individual rotated Majoranas.
Hence the gap is at least $4q/n$, which implies (11),
and the minimum has multiplicity $2^n/2^{n/2}=2^{n/2}$.

Finally the ground space can be identified with the
left endpoint data at species zero by the scaled
unitary from [the spectral proof](SPECTRUM.md).
In this basis the $B_i$ become $\beta_i$. All the
even $\alpha$ products commute with them. When the
[endpoint algebra](SWEEP.md) is full on the even
$\alpha$ products, fixing the spectator minimum
retains that entire algebra faithfully. Indeed the
$2^{n/2}$ spectator sign spaces carry equivalent
representations by the same Majorana flips, and
together they gave a faithful representation.
This is an algebra statement on the first splitting.
The finite-$\epsilon$ path has extra terms at higher
orders.

## Reproduction

Codex GPT-6, 2026-12-19. No independent review. Run
`python3 spectator.py` here with NumPy, about one second.
The [script](spectator.py) checks the boundary
projections and triple gaps, and compares the projected
physical operator against the full weighted Majorana
spectrum at even lengths through six and four choices
of parameters. [Output](spectator.txt) lists the gaps,
the bound (11), degeneracies and maximum discrepancies.
