# A one-bit wall shift has no intercell return at second order

**[Proved, domain-reader compression.]** One can move
the [entangled wall](README.md) by a site and send an
arbitrary complex two-by-two matrix $M$ with the transferred
bit. The virtual shift to lengths $n+1,n-1$ and back,
however, acts only on the tape which lost a bit. If $M$
is proportional to a unitary even this return is scalar.
This is a restriction on one proposed coupling. It does
not address two-site shifts, other wall interactions or
all higher orders.

Assume $n\ge1$, $w,g>0$, any real uniform species mass
$m$ as in the [spectrum calculation](SPECTRUM.md), and
positive energy cost for the length change. To use the
result on the unrestricted chain assume strict selection
of length $n$, for example (4) there with $m=0$. Take at
least three cells. Take $U\to\infty$ first at fixed
length, then a small perturbation strength $\lambda$.

## Literal perturbation

Add the following bond and its adjoint at every position:
$$
       \lambda\sqrt2\sum_{d,c} M_{dc}
                         |\phi\rangle\langle X_d X_c|.
$$
Here $\lambda$ is real. For generic complex $M$ this adds
eight reversible entries to the earlier nine. An overall
norm of $M$ can be absorbed into $\lambda$. The original
large ratio relative to $w$ persists.

For $XX\to YX$ the preceding site must be Y or the result
contains XYX. Thus the first X is in the wall. The second
must be a free X bit, since a following Y would make YXY.
Contracting the old and new Bell pairs sends the free bit
$c$ to the new left-tape bit $d$ with coefficient
$\lambda M_{dc}$. This is exactly a shift right of the
wall. Its adjoint shifts left. In a selected layout every
single shift changes the lengths. Two shifts reaching a
selected layout must undo each other at the same wall,
since shifting to another translate requires moving all
walls.

## The endpoint identities

Write $K_n$ for the price-free path Hamiltonian on $n$
bits, $P_n$ for its ground projection and $E_n$ for its
ground energy. At either end let
$$
 J_n:\mathcal H_n\otimes\mathbb C^2\longrightarrow
                        \mathcal H_{n+1}
$$
add a bit at that end, with no step past the new bit.
Use the physical, ungauged species convention. The
adjoint removes an end bit when it is free, and vanishes
on the new terminal position. For any function on the
finite spectra the following two operators are scalar
on their indicated spaces:
$$
\begin{aligned}
 &(P_n\otimes I)J_n^\dagger f(K_{n+1}) J_n(P_n\otimes I)
                         &&\text{on }\operatorname{ran}(P_n)\otimes\mathbb C^2,\\
 &P_n J_{n-1}(f(K_{n-1})\otimes I)J_{n-1}^\dagger P_n
                         &&\text{on }\operatorname{ran}(P_n).
\end{aligned}                                                     \tag{5}
$$

It suffices to use resolvents and take spectral residues.
At the terminal of the old path write $G(z)$ for its
diagonal resolvent block. From (2) in the
[spectrum proof](SPECTRUM.md) this is a scalar plus
a vector in a real Clifford family, allowing complex
coefficients. In physical coordinates at the left end
the generators are $Z_c,X_c\alpha_i$ and at the right
end $Z_c,Y_c iP\alpha_i$, with $P$ bit parity and
$\alpha_i=Z_{<i}X_i$.
At the ground pole the terminal restriction of $P_n$
is a positive multiple of a sign projector $p$ for
a unit vector of that family. Thus the terminal map
on the ground space is a scaled unitary onto $p$.
For every vector $V$ in the family, $p V p$ is scalar
on $p$, since its perpendicular part exchanges signs.
A generator anticommuting with the whole family has
zero compression.

### Extension

Let $T$ be the hop from the old terminal to the added
vertex. On the species and the new bit $b$ put
$F=-wI+gX_c X_b$ and $V=\operatorname{diag}(Z_b,I)$
in species order. The literal table gives $T=VF$ on the
right and $T=FV$ on the left. Write
$A=w^2+g^2,B=w^2-g^2,C=2wg$.
The self energy from the new vertex on the old terminal is
$$
 \Sigma=T^\dagger(z-m Z_c)^{-1}T
       ={z(A-CQ)+mB Z_c\over z^2-m^2},
$$
where $Q=X_c X_b$ on the right and $Q=Y_c iZ_b X_b$
on the left. Both anticommute with the respective old
family. At $B\ne0$ the inverse of $\Sigma$ is in the
same scalar and vector span.

With $R=(z-K_n)^{-1}\otimes I$ and $\iota$ the injection
at the old terminal, the extended resolvent restricted
by $J_n$ is
$$
       R+R\iota(\Sigma^{-1}-G(z)\otimes I)^{-1}\iota^\dagger R .
$$
This follows by eliminating the new vertex and multiplying
out. Each middle inverse is again scalar plus a Clifford
vector since the square of the vector is scalar.
Sandwiching by the old ground projection replaces the
outer $R$ factors by $(z-E_n)^{-1}$. Compression of the
middle inverse by $p\otimes I$ kills $Q$ and leaves a
scalar, including on the added bit. At $B=0$ take a limit
from unequal strengths at nonreal $z$ using the isolated
constant-rank ground projection. This proves the first
identity.

### Deletion

Now regard $K_n$ as the extension of $K_{n-1}$ and put
$E=E_n$. The previous path has bottom strictly above
$E$ by the [endpoint argument](SPECTRUM.md).
If $\psi$ is in $P_n$ with terminal value $u$, then
$$
 J_{n-1}^\dagger\psi=
       ((E-K_{n-1})^{-1}\otimes I)\iota T^\dagger u .
$$
In (5) this leaves a terminal matrix of the form
$T(G_h\otimes I)T^\dagger$, with $G_h$ the old terminal
block for $h(x)=f(x)/(E-x)^2$. By spectral residues it
is scalar plus a vector in the old family, also when
the old path has zero bits. Sandwiching by $T$ sends
$Z_c$ to $B Z_c$, and each old data generator to $B$
times its extension by the extra prefix or suffix parity.
It sends the identity to $A-C Q'$ where $Q'$ is the
new data generator at the new terminal. These formulas
follow directly from $VF,FV$. Hence the result is in
the new scalar and vector span and compresses to a
scalar on the new ground space.

## Two cells

For a shift right use $J_{n-1}^\dagger$ on the right
cell, apply $M$ to its output bit, and use $J_n$ on the
left cell. Call the product $S$, suppressing permutations
of tensor factors. The second-order correction for that
direction, compressed to the two ground spaces, is
$$
 -S^\dagger(K_{n+1}\otimes I+I\otimes K_{n-1}-2E_n)^{-1}S.
$$
The price cancels. By hypothesis the denominator is
positive. Use its integral of the two heat kernels at the
same time, times $\exp(2tE_n)$. The first line of (5)
leaves identity on the left tape and on the moved bit.
The other side therefore sees only the insertion of
$M^\dagger M$ on that bit during deletion. If it is
scalar the second line of (5) finishes the proof. For a
shift left the roles reverse and the inserted matrix is
$M M^\dagger$. There is no two-cell interaction at this
order for any $M$.

## Verification

Codex GPT-6, 2026-12-19. No independent review. Run
`python3 shift.py` here with NumPy, about a second.
The [script](shift.py) uses the full physical path matrices
for $n=1,2,3$ and both ends at three parameter settings.
It checks (5) at three heat times, then builds the two-cell
inverse return for a unitary and a nonunitary bit map.
The [table](shift.txt) gives the length cost, errors for
extension and deletion, maximum intercell residual,
unitary scalar error and actual single-tape deviation
for the nonunitary map. The test of the return starts
after the bond compression.
