# Removing all excited labels at fixed couplings

**[Proved]** Use [the transfer estimate](TRANSFER.md) with
the exponential weight specified below. On a ring of $J$ cells
and $N$ time steps let $d_*=\min(J,N)$. There are $n$
complex Grassmann pairs per cell and temporal link. Use
spatial and temporal continuation signs $\sigma,\theta\in\{\pm1\}$.
Let $\mathcal L$ be the pair contraction defined below. Then
for all sufficiently large $J,N$ of either parity,
$$
 \begin{split}
 \operatorname{Tr}\mathcal T^N
   &=\tfrac12\sum_{p=\pm1}(Z_{-p,-1}+p Z_{-p,+1}),\\
 Z_{\sigma,\theta}
   &=\mathcal L\exp\left[G^0_{\sigma,\theta}
           +\mathcal P_{\sigma,\theta}K+R^{\sigma,\theta}_{J,N}\right],
 \qquad
 \|K\|_1\le C_s t^2,\quad
 \|R^{\sigma,\theta}_{J,N}\|_1\le C_s e^{-d_*}.                  \tag{1}
 \end{split}
$$
Here $G^0$ is the sum over rows of the log kernels of
$\exp(-s H^0_\sigma)$ for the *quadratic* Majorana reference
on the ring, with the temporal continuation on the last link.
It includes a scalar and pairing terms. $K$ is a translation
invariant even interaction on the plane, with the reflection
property below. The remainders are even. In general there is
no equality of the numbers of input and output variables.
The signs and hard-core expansion use
[sections 5, 7 and 8 of the nine-state proof](../../codex/work_Cd63d/PROOF.md).
We give details for the different local spaces, modulo-four
selection rule and anomalous reference.

## The direct sum and the charge

Identify one cell as a **subspace** of data times labels.
On $Z_x$ allow arbitrary $n$ bits with label 0. For every
basis vector in its orthogonal complement introduce a separate
nonzero label and allow only the all-zero bit state with that
label. Use charge eigenvectors there. All tile matrices are
extended by zero on disallowed pairs. An unused cell transmits
all bits with label 0. This convention gives the original trace
exactly, including consecutive excited links. No factorization
of the excited physical space or divisibility of its dimension
by $2^n$ is needed.

Write $q(\alpha)$ for the label's charge modulo four and
$q(0)=0$. The physical charge is $2N_{\rm bits}+q(\alpha)$
modulo four. After expanding the transfer on each row fix
the vertical labels, including the temporal closure. For a
tile $I$ with input and output labels $\alpha,\alpha'$ the
bit-number change $d$ satisfies
$$
         2d=\sum_{x\in I}\big(q(\alpha_x)-q(\alpha'_x)\big)
                         \pmod 4 .                               \tag{2}
$$
If the sum is odd the tile vanishes. Otherwise the **parity**
of $d$ is fixed independently of its matrix element. Join
tiles through every nonzero label on a vertical link. Within
a connected component the right sides sum to zero modulo four,
so the sum of the tile parities is even, also for winding
components. Attach to each nonzero link a binary occupation
$\rho$ with incident sum $d$ modulo two at each tile. A spanning
tree solved from the leaves, with all other unknowns initially
zero, gives a solution. Average over all solutions separately
on each component. Vacuum links have occupation zero. This
inserts a factor of one and respects time reversal of the graph.

Append one temporary fermion mode **after** the bits of each
cell and use the corresponding occupation matrix units at
the tiles in ordinary spin order. On unused cells project
this mode to zero. Every augmented tile is even and the
spin trace is unchanged since successive occupations match.

## Signs and polynomial contraction

Use increasing cell and mode order, starting at a fixed cut.
In augmented parity $p=\pm1$ the spin matrix of an even
interval is its fermion matrix with seam $\sigma=-p$.
For a crossing interval cyclically moving a tail with $r$
particles past the remaining $m-r$ gives Fock sign
$(-1)^{r(m-r)}=(-p)^r$, $p=(-1)^m$. Apply this to the bra
and ket. By evenness the same twist can instead be given to
the other piece. This also proves cancellation of spectator
signs on noncrossing tiles. Use the cut order for a full ring
tile. No intermediate data-only parity is assumed.

The link out of row $r$ has variables $\bar\psi_{x,r,i}$
and $\psi_{x,r,i}$, also temporarily for the extra mode.
On a matrix unit the kernel is the product of occupied
output bars at row $r$ in increasing order followed by the
occupied input variables at row $r-1$ in decreasing order.
Use the spatial continuation on crossing gates and $\theta$
on input legs at row zero. Contract by the product of pair
rules
$$
 \mathcal L(1)=\mathcal L(\psi\bar\psi)=1,\qquad
 \mathcal L(\psi)=\mathcal L(\bar\psi)=0
$$
after anticommuting the variables into pairs. The kernel
of an identity on the data in a tile is
$I_{I,r}=\exp(\sum_{x\in I,i}\bar\psi_{x,r,i}\psi_{x,r-1,i})$.
For disjoint even gates the product is the graded kernel,
since moving a block of inputs past another whole even
gate gives no sign. Multiply rows in descending time order.
Each internal link then matches the reversed inputs to
forward bars with sign one. The closing link has bars first,
giving $(-\theta)^{m}$ for $m$ occupied closing modes. Thus
$\theta=-1$ gives the ordinary trace and $\theta=+1$ its
parity insertion. Applying the projector of parity $p$
gives the first equality of (1).

Factor out the data identity from every gate by multiplying
each tile by $I_{I,r}^{-1}$ and placing the full identity
kernel outside. Augmented tile kernels are even, so gather
each connected component before contracting its temporary
variables. Contract with the actual exterior signs. The
result, summed over internal labels and averaged over
decorations, is even in data variables by (2). Every exposed
link is vacuum. Two components are compatible precisely when
their sets of gate locations are disjoint. Their product
has no further sign. This gives an exact sum of disjoint
components times the full data identity.

On a component contained in one lifted chart the calculation
commutes with continuation from the plane. Changing a whole
augmented tile's period index multiplies all its legs by
the same sign and hence has no effect. Assign each lifted
site its spatial period and each gate its output time period.
The input time index changes across the closing link exactly
as given by $\theta$. Each occupied temporary link now has
equal signs on its two ends and these cancel in contraction.
The remaining signs act only on the retained data variables.

## Norms and logarithms

Assign both $\bar\psi_{x,r,i}$ and $\psi_{x,r-1,i}$ to gate
$(x,r)$. For interactions on connected sets of gates use
$$
 \|K\|_\mu=\sup_z\sum_{A\ni z}e^{\mu|A|}
       \sum_{\rm monomials\ m}|K_A(m)|.
$$
The inner sum is over coefficients after ordering the
generators, with constants included and their supports
retained. Use nearest neighbours in space and time for
connectivity. If $D=2\cdot5^{n+2}$ is the physical cell
dimension, a length-$l$ tile costs at most
$B^l\|D_I\|$ with $B=(D+1)^2 2^{3n}$.
Indeed count at most $(D+1)^{2l}$ label choices on the two
sides, $2^{2nl}$ bit matrix entries per choice, and
$2^{nl}$ from the inverse identity. Resolving zero extensions
can only lower that bound. Decoration averages do not
increase the majorant and the pair contraction costs at most
one in coefficient norm. A consistent label choice already
determines every link used for connectivity.

Take $k=20+\log B$ in the transfer theorem. Substitute
$D_I^0+(D_I-D_I^0)$ and multiply the norm of each difference
by $a t^{-2}$ with a small fixed $a>0$ depending on $s$.
First take $s$ small enough for the reference and then $a$
small enough so the weighted input at exponent 15 after the
factor $B^l$ is below $1/12$. Forming the connected components
costs one exponent in the rooted-tree bound of
[the transfer proof](TRANSFER.md), with up to three relative
time shifts for the intersections. Indeed each parent of
length $l$ now sees a child weight sum at most $3l/12$ at
the higher exponent. The result at exponent 14 is bounded
by $1/12$.

The ordinary logarithm of the disjoint sum uses just connected
overlap graphs on lists of these components. This holds by
expanding the factors $1-1_{\rm overlap}$ with the ordered
list factor $1/j!$, then grouping by graph components. The
absolute alternating coefficient on each fixed list is at
most its number of spanning trees. To see this, order the
edges distinctly and group connected graphs by their increasing
greedy tree. An extra edge is optional exactly when it is
later than all edges on the tree path between its ends.
Each resulting Boolean interval contributes zero or a single
sign. The tree bound with no time shift now bounds the log at
exponent 10 by $1/12$. These sums also prove the exponentiation
identity by absolute convergence from zero activity. The
identity kernel adds its quadratic logarithm. The difference
from the reference log contains a difference tile in every
term, giving a bound $O_s(t^2)$ after removing the extra
weight.

On the plane the log difference $K$ is translation invariant
and invariant under the antilinear order-reversing involution
$$
  (\bar\psi_{x,r,i})^*=\psi_{x,-r-1,i},\qquad
  (\psi_{x,r-1,i})^*=\bar\psi_{x,-r,i}.
$$
This follows by adjointing each Hermitian tile and reversing
the label histories, with the same averages, inverse identity
and contraction.

## Why the reference is Gaussian

All reference tiles are vacuum and even. On an open interval
their summed row is the kernel of the exponential of the
quadratic fermion operator, by the local Jordan–Wigner
calculation. The same holds on a ring for nonwinding products
with their seam continuations. For a quadratic generator $H$
written in normal order the kernel of $\exp(-sH)$ solves
$$
 \partial_s F=-H(\bar\psi,\partial_{\bar\psi})F,\qquad
      F(0)=\exp(\bar\psi\cdot\psi_{\rm in}),
$$
using left exterior derivatives. This follows on occupation
matrix units by insertion and deletion of their bars.
If $F=\exp B$ with $B$ scalar plus quadratic, then the
right side divided by $F$ is again scalar plus quadratic,
since each first derivative of $B$ is linear and each second
derivative constant. The formal differential recursion
therefore gives only these degrees in the log. It includes
$\bar\psi\bar\psi$ and $\psi_{\rm in}\psi_{\rm in}$ terms
when the Hamiltonian pairs fermions. The scalar at real time
step $s$ in this imaginary-time transfer is the logarithm of
the strictly positive vacuum matrix element.

For the uniform bound and the full twisted free row, one can
apply the spatial grouping and log argument above directly
to the even **fermion** interactions defining $H^0_\sigma$.
In the exponential expansion use their usual product on the
full fermion ring, including for a winding union. Disjoint
even factors commute, the same spatial tree estimates hold,
and the conversion from operator to polynomial costs at most
the same $B^l$. This convergent logarithm agrees with the
formal recursion at the origin. On all short unions it agrees
term by term with the spin reference log by choosing a lifted
interval and continuing the two pieces of any seam. Thus
possible discrepancies from using a cut-ordered **spin**
tile on a whole winding union are confined to large supports.
This also explains why replacing the scalar by zero in the
reference would generally be incorrect.

Finally $\mathcal P_{\sigma,\theta}$ uses all translates of
the plane interaction of support size $<d_*/4$, continued
with both signs. Any such connected union including its
component links and overlaps has a unique lift up to translation
by periods, since a noncontractible path needs at least $d_*$
steps. The remaining terms of both torus logs have norm at
exponent one at most $C_s e^{-9d_*/4}$ from their exponent
ten bounds. This proves (1), retaining winding effects in
the exact equality. It uses no division by a fermion determinant.

## Checks

**[Numerical and finite exact]** In this folder run
`python3 signs.py` (standard library) and
`python3 gaussian.py` (NumPy and SciPy), about three seconds
total. [Recorded output](tests.txt). The [exact sign test](signs.py)
enumerates two small tilings of three cells and two rows
with two-bit vacuum states and three distinct excited charges.
It checks the parity sum for every allowed matrix-unit history
and every decoration, including odd vertices, nonzero net
number changes at individual tiles and both seam signs.
There are 12,690 histories and 29,592 decorations across the
two tests. The [Gaussian test](gaussian.py) uses an independent
two-bit quadratic control with pairing, comparing all entries
of the matrix exponential with Pfaffian minors of the measured
quadratic kernel. At three and four cells, both twists, maximum
error $1.78\,10^{-15}$. These are local algebra checks, not an
infrared test of the seven-state bond.

Codex (GPT-6), 2026-12-19. No independent review.
