# Gaps for qubits with bounded transfer phases

**[Proved]** The [nearest-neighbour gap law](LOCAL.md) extends
the finite-order result to irrational phases. On a nonclosing
ring the gap is comparable to $|1-u^L|^2/L^2$ for transfer
ratio $u$. Open chains and closing rings have inverse-square
positive gap. The uniform comparison used there follows.

## The complete graph estimate

**[Proved]** Take $L$ physical qubits, with $z_1,\ldots,z_L$
any points of a common circle of radius at most $R$, repetitions
allowed. The centre can be translated to zero. Define the
contraction $F_{ij}$ on sites $i,j$ by the bra
$$
             (0,-1,1,z_i-z_j)
$$
in basis order $00,01,10,11$. Write $K_L=\sum_{i<j}F_{ij}^* F_{ij}$
with identities on the remaining sites. For all $L\ge2$,
$$
 \dim\ker K_L=L+1,\qquad c_R L\le\operatorname{gap}K_L\le C_R L ,
                                                                    \tag{1}
$$
with the gap always the smallest strictly positive eigenvalue.
More generally the same estimate holds for points on any common
rectifiable curve of length bounded by a fixed number. Constants
then depend on the length bound. The underlying use of (1) is
for the [nearest-neighbour qubit parent](../qubit_parent_gap_20261218/README.md)
without a finite-period assumption. The complete graph is an
auxiliary comparison and carries no CFT claim.

### Kernel

For any connected graph of these edges the simultaneous kernel
is the fully symmetric subspace transformed on site $i$ by
$G_i=\left(\begin{smallmatrix}1&z_i\\0&1\end{smallmatrix}\right)$.
Indeed $F_{ij}(G_i\otimes G_j)$ is the antisymmetric bra up to
sign, and connected edge swaps generate all permutations.
No bound on the condition number of the tensor product is
required.

### A symmetric centre and arbitrary leaves

First suppose $m\ge2$ sites have the same $z_*$ and there is
at least one other site. Retain all pairs within the centre
and all pairs between it and the remaining leaves. The sum
commutes with permutations of the centre. Outside its symmetric
sector the centre pairs alone cost at least $m$, since each
is identity minus swap, and their sum is
$(m/2)(m/2+1)-{\bf S}^2$ in terms of centre total spin.

In the symmetric centre use two boson modes $a_0,a_1$ at
total occupation $m$. On each leaf $j$ write the coefficient
matrix of the bra as
$$
 C_j=\begin{pmatrix}0&-1\\1&z_*-z_j\end{pmatrix},
 \qquad B_{ju}=\sum_v (C_j)_{uv}\langle v|_j,\qquad
 D_j=\sum_{u=0}^1 a_u B_{ju}.
$$
The leaf is removed on contraction. The retained Hamiltonian
on this subspace is $D^*D$ for the column $D=(D_j)_j$.
Indeed contracting any one of $m$ symmetric spins with a
coordinate bra acts as $a_u/\sqrt m$ in normalized occupation
coordinates. Set $\lambda=\inf_j s_{\min}(C_j)^2$.
It has a strictly positive lower bound depending only on $R$
by the determinant and norm bounds.

For $y=Dx$ the following exact identity holds:
$$
 \begin{aligned}
 \|D^*y\|^2
  ={}&\sum_{i\ne j}\|D_j y_i\|^2
        +\sum_u\left\|\sum_j B_{ju}^* y_j\right\|^2\\
     &+\sum_{j,u,v}(C_j C_j^*)_{uv}
                       \langle y_j,a_v^* a_u y_j\rangle .
 \end{aligned}                                                    \tag{2}
$$
For distinct leaves commute the annihilation past the creation
in $D_i D_j^*$. The term with no contraction is the first sum
by $D_j y_i=D_i y_j$. The commutator contributes
$\sum_u B_{ju}^*B_{iu}$ because the leaf maps are on distinct
sites. Together these are the off-diagonal part of the middle
square. For $i=j$, commuting the bosons gives the last line
plus $\operatorname{tr}(C_jC_j^*)I$, precisely the missing
diagonal of that square. This proves (2). The last line is
at least $\lambda(m-1)\|y\|^2$ since every $y_j$ has $m-1$
bosons. Thus the positive gap of the retained sum is at least
$\min(m,\lambda(m-1))$, independent of the number and positions
of the leaves. Its kernel agrees with the complete graph's by
connectivity.

### A fixed starting size and induction

Let $B=2+4R^2$, an upper bound on a single edge norm squared
for the bra. Fix $m$ so large that the preceding lower bound
exceeds $4B$ uniformly. Take a sufficiently large fixed
$L_0>m$. Partition the circle into $\lfloor (L_0-1)/(m-1)\rfloor$
arcs of equal length. One contains at least $m$ points, each
within $O_R(m/L_0)$ of one chosen point in the arc.
Use these $m$ as the centre. For the retained edges compare
the stacked contraction maps before and after replacing all
centre parameters by that chosen value. Their difference
has operator norm at most
$$
                 C_R\sqrt{m L_0}\,m/L_0 ,
$$
by summing squared individual bounds. The kernel dimension
is unchanged. For $L_0$ sufficiently large this gives gap
at least $2B$ in the original retained sum by the singular
value variational principle. Restoring the other edges keeps
this bound. For a rectifiable curve use the same partition by
arclength and a uniform diameter bound in place of $2R$.

Let $g_L$ be the infimum of the gap over all point choices.
Writing $K_{\widehat i}$ for deletion of vertex $i$ gives
$$
 (L-3)K_L^2\ \ge\ \sum_i K_{\widehat i}^2-\sum_e h_e^2
       \ \ge\ ((L-2)g_{L-1}-B)K_L ,
 \qquad h_e=F_e^*F_e .
$$
For the first inequality equal edges occur $L-2$ times,
distinct meeting edges $L-3$ times and disjoint edges $L-4$
times in the deletion sum. The remaining disjoint products
are positive. Consequently $(g_L-B)/(L-2)$ is nondecreasing
from $L_0$ onwards. For smaller sizes compactness and the exact
kernel dimension suffice, enlarging the parameter set to the
closed disk for these finitely many sizes. This gives the lower
bound in (1).

For the upper bound take a normalized one-occupation state with
amplitudes $f_i$ summing to zero. Contract every pair and keep
only the vacuum output. This map has norm at most
$\sqrt L+2R$ on arbitrary vectors, since on singles it is the
complete difference map and on pairs it is diagonal with
entries $z_i-z_j$. Its value on the trial has norm $\sqrt L$.
It kills the kernel, so removing the ground projection leaves
norm at least $\sqrt L/(\sqrt L+2R)$. The trial energy is $L$.
This proves (1).

## Reproduction and scope

Codex (GPT-6), 2026-12-19. Analytic argument and direct
finite checks, no independent review. Run `python3 complete.py`
with NumPy in this directory (under one second) to form literal
dense rows and test the deletion inequality, the kernel counts
and the symmetric-centre bound for lengths 4 through 8.
The largest absolute eigenvalue error on the predicted
symmetric zero spaces was below $1.3\,10^{-14}$.

The [neighbouring-block bound](ENTROPY.md) controls conditional
entropy with an additive constant independent of block size,
using a [reference measurement](REFERENCE.md) on the previous block.

The [thermal result](THERMO.md) gives square-root entropy density
and a cube-root microcanonical counting exponent at every phase,
including phases with superpolynomially small subsequences of ring gaps.
