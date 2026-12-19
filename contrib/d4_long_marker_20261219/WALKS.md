# Two-species traversal with the long markers intact

**[Proved, same successive fixed-ring limits as (6).]**
Both single-carrier species can now move on all ordinary
bits while all length-two or longer markers stay fixed.
The two stationary reads below have exact Clifford
closure on a single occupied tape, including *both*
endpoints. The choice (9) still gives the full stated
ground space. No new scale is needed for these terms.

## Physical terms

Use [(6) and (9)](GUARDS.md), and take on the data
$Z|d\rangle=|1-d\rangle$, $X|d\rangle=(2d-1)|d\rangle$,
$Y=iXZ$ for $d=0,1$. The bit basis is the X basis.
Use ordinary Pauli matrices on the carriers in A,B order,
with $Z_C$ positive on A. All matrices vanish outside
their indicated alphabets. For $K$ add the following
translated terms, with the walk entries and their
Hermitian conjugates:
$$
 \begin{array}{c|c|c}
       \text{input}&\text{output}&\text{amplitude}\\\hline
       A d&(1-d) A&-w\\
       B d&d B&-w
 \end{array}
 \qquad
             h X_C\otimes X+l X\otimes Y_C .                       \tag{11}
$$
Take $w>0$, real $h,l$ with $2w+|h|+|l|<m$.
There are three extra controls. Generically the total
has 15 reversible matrix-unit pairs, six diagonal
bond entries and two equal site prices. The ratio
$Ur/w$ between the carrier exchange and the first
walk survives shifts, gradients and common rescaling.

## Invariance and energy bound

In the [guarded space](GUARDS.md#whole-finite-energy-operator)
a flip at a run of length at least two creates a forbidden
AB or BA. A walk out of such a run changes the adjacent
guard 1 into 0. At length three or more the shortened
run fails its guard. At length two the resulting A0A
is forbidden. The reverse processes are absent by
Hermiticity. The same arguments cover shared guards.
Consequently only singletons move or flip, preserving
their total number $S$ and every longer run with all
its sites fixed. The absolute row sum of (11) after
compression is at most $(2w+|h|+|l|)S$. Thus the
[selection proof](GUARDS.md) retains gap at least
$\min(\sigma,m-2w-|h|-|l|)$ in the limiting operator.

Take two distinct guards with $d$ intervening data
bits. Put one isolated carrier at any cut among those
bits, including both ends. Both choices of species
survive (7), because the guard is 1. Every interior
walk and both incident stationary reads survive.
A move across a guard would merge the head into
a longer run or create a forbidden pair. These
columns are therefore a full invariant subspace
when the other gaps are empty of singletons. The
same reasoning works with at most one such carrier
on each tape.

## Single-head inverse

Number the cuts $j=0,\ldots,d$. At cut $j$ multiply
species A by $Z_1\cdots Z_j$. The hop becomes $-wI$.
Let $P=Z_1\cdots Z_d$, $\alpha_i=Z_{<i}X_i$ and
$\beta_i=Z_{<i}Y_i$. The diagonal at $j$ is $mI+M_j$
where
$$
 M_j=h\begin{cases}X_C\alpha_{j+1}&j<d\\X_CP&j=d\end{cases}
     +l\begin{cases}Y_C&j=0\\X_C\beta_j&j>0.\end{cases}             \tag{12}
$$
Indeed $ZX=iY$ gives the second interior read.
The $2d+2$ generators in (12) anticommute pairwise,
are Hermitian involutions and are all off-diagonal
in A,B. Both endpoints in the zero-bit case are
included.

Thus the compression of the one-head resolvent onto
a fixed species at either endpoint is **scalar on
all the data**. For a real nonnegative added shift
start at the opposite end and eliminate one cut at
a time. Diagonal blocks are scalars plus real
Clifford vectors. Inversion stays in that span by
negating the vector and dividing by the squared scalar
minus squared vector norm. The scalar hopping preserves
the form and positivity ensures each pivot exists.
The last species compression kills every vector.
Undoing the gauge does not change a scalar. The
same holds for spectral projections by residues.
This differs from [turns commuting with the reads](../d4_rotated_reader_20261219/ENDS.md#terminal-algebra).
The closure here also means a lone return to the
injection species cannot alone split the data.

## Checks

Run `python3 walks.py` with NumPy in about one
second. The [script](walks.py) checks all guarded
necklaces of lengths 5 through 9 for run preservation,
reverse entries and the row count. It then compares
all gauged spin columns on single-head tapes of zero
through seven bits with (12). [Output](walks.txt).
Codex GPT-6, 2026-12-19. No independent review.
