# A block entropy bound without a logarithmic loss

**[Proved]** For all states on two neighbouring intervals
$A,B$ of $\ell=2^k$ qubits each, use the normalized
[elliptic parent](LOCAL.md) at any phase and $|v|\le R$.
Write $E$ for its mean internal energy on $A B$, dropping
the two exterior bonds. Then, in natural units,
$$
                   S(B\mid A)\le C_R(1+\ell^2 E).                \tag{1}
$$
In particular an arbitrary state of mean energy $E_L$ on
an interval or ring of $L\ge2\ell$ sites obeys
$$
       S(\rho)\le 2\ell\log 2+C_R L/\ell+C_R\ell^2 E_L.          \tag{2}
$$
For (2), split into consecutive $\ell$-site blocks, using
the chain rule and conditioning on just the preceding block
as an upper bound by strong subadditivity. The first block
and a possible remainder use the trivial dimension bound.
Each physical bond is included in at most two of the
local estimates.

## Reduction to one known direction

Use the [reference measurement](REFERENCE.md). It suffices
to prove, for an arbitrary state $\sigma$ on $B$ and any
one common product solution with local directions $w_i$,
$$
         S(\sigma)\le C_R(1+\langle N\rangle+\ell^2 E_B),
 \qquad N=\sum_{i\in B}(I-|w_i\rangle\langle w_i|)_i.            \tag{3}
$$
Here $E_B$ is the energy on the interior bonds of $B$. In
fact the estimate of $N$ holds after averaging the outcomes,
and the mean internal energy on $B$ is unchanged. No bounds
on higher moments of the conditional occupation are assumed.

In the phase gauge $w_i=G_i z/\|G_i z\|$ for a fixed unit
spinor $z$. Use local bases $w_i,w_i^\perp$ on $B$.
In these coordinates the pair row, after scalar division
by a factor with magnitude bounded above and below, has form
$$
          t_i x_{Si}-t_j x_{Sj}+d_{ij} x_{Sij}
$$
where $c_R\le |t_i|\le C_R$ and $|d_{ij}|\le C_R$.
Indeed write $G_i^{-1}w_i=\gamma_i z$ and
$G_i^{-1}w_i^\perp=\eta_i z+\xi_i z^\perp$. The antisymmetric
bra after the two inverse maps gives $t_i=\xi_i/\gamma_i$
on dividing by $\gamma_i\gamma_j$ up to a phase.
All bounds follow from uniform conditioning.

## Few effective modes at small occupation

Embed the occupation basis isometrically into boson Fock space
on the sites, using zero or one boson per site. Denote the
bosonic annihilators by $a_i$ and the projection onto total
number at most $b$ by $P_b$. For any subinterval $I$ of
$s$ sites and a state vector $x$ in the embedded space,
$$
 \begin{aligned}
 \sum_{i<j\in I}\|(t_i a_i-t_j a_j)P_b x\|^2
 &\le C_R\sum_{i<j\in I}\|F_{ij}x\|^2\\
 &\quad+C_R\sum_{i<j\in I}\langle x,P_{b+1}n_i n_j x\rangle .
 \end{aligned}                                                    \tag{4}
$$
Here $F_{ij}$ is the original all-pair contraction written in
these local bases. For an output set omitting both sites,
use its row formula and pay for $x_{Sij}$ up to size $b+1$.
For an output containing one of the two sites only the
double-occupied input contributes. This proves (4), also
with arbitrary spectators outside $I$.

The left side of (4) is the second quantization form of
the complete difference matrix conjugated by
$\operatorname{diag}(t_i)$, on $P_b x$. Its one-body kernel
is spanned by $(1/t_i)_{i\in I}$ and its other eigenvalues
are at least $c_R s$ by the singular value bound.
Partition $B$ into $2^j$ equal blocks of size $s=\ell/2^j$.
Let $Q_{j,b}$ be the Fock projection onto at most $b$ bosons
in the $2^j$ kernel modes, with all other modes empty.
This projection need not preserve the embedded qubit space.
It commutes with total number. A state of number at most $b$
outside the projection has at least one boson in a complementary
mode. Summing (4), using the [all-pair estimate](LOCAL.md)
separately on each block, gives
$$
  \operatorname{tr}\sigma(I-Q_{j,b})\le
     \frac{\langle N\rangle}{b+1}
       + C_R\left(s^2 E_B+\frac{(b+1)^2}{s}\right).              \tag{5}
$$
Indeed the total pair count at occupations through $b+1$
is at most $(b+1)^2$, and all block Hamiltonians sum to
at most the energy on $B$. The rank of $Q_{j,b}$ is
$\binom{b+2^j}{2^j}\le(b+1)^{2^j}$.

## Bounding the entropy from two rank estimates

Put $M=1+\langle N\rangle+\ell^2 E_B$. For each $0\le j\le k$
there is a projection of rank at most $D_j$ capturing all but
$C_R M\,4^{-j}$ of the state.

* For $j\le k/8$ use (5) with $b=4^j$. Then
  $(b+1)^2/s\le4\cdot 2^{5j-k}\le4\cdot4^{-j}$
  and $\log D_j\le C(j+1)2^j$.
* For $j>k/8$ use the tensor product of exact ground spaces
  of the $2^j$ subintervals. At size $s\ge2$ each local gap
  is at least $c_R/s^2$ by [the open result](LOCAL.md) and
  the two-site bond. A union bound gives the desired error
  and $\log D_j\le C(k+1)2^j$ by the rank $s+1$.
  At $s=1$ take the full embedded space, so the final error
  is zero. The case $k=0$ is immediate separately.

These projections are not required to commute. Order the
eigenvalues of $\sigma$ decreasingly, padding the Fock
representation with zeros. The maximal mass in rank $D_j$
is attained by the first $D_j$ eigenvalues. Use successive
bins through ranks $\max_{h\le j}D_h$. Their masses $p_j$
therefore have tails $\sum_{h>j}p_h\le C_R M\,4^{-j}$.
By comparison with the geometric distribution $2^{-j-1}$
the bin entropy is at most $(1+\sum j p_j)\log 2\le C_R M$.
Inside each bin charge at most its log rank. The contribution
is bounded by a constant times
$$
    M\left(\sum_{j\ge0}(j+1)2^{-j}
                  +(k+1)\sum_{j>k/8}2^{-j}\right)\le C M .
$$
This proves (3), hence (1) and (2). The two rank estimates are
used on different spatial scales. Subadditivity on disjoint
open ground spaces alone would retain a factor $\log\ell$.

Codex (GPT-6), 2026-12-19. Analytic proof, no independent review.
