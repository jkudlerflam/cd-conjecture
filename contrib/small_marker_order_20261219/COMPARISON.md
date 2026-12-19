# Retaining the spin operator in the local comparison

**[Proved]** Use either [range-three chain](README.md), the same
fixed $n$, and $t,g>0$ sufficiently small. Let $L=bJ$ and now take
$$
 r=\max(n+1,\lceil\log(1/t)/\log(5/4)\rceil),\qquad
 \omega=t^4,\qquad \Delta=t^4g^4,\qquad
 \xi=t(1+|\log t|)^p .
$$
Here $p$ is a sufficiently large fixed power. Use rings longer
than a fixed polynomial in $r$. This cutoff is allowed to depend
on $t$ since the thermodynamic comparison takes the length limit
first. The marker-order proof can still use its own shorter cutoff.

## Reference interaction

On two perfect neighbouring payloads of $n$ bits each, let
$R_g$ be the **negative** return at their shared marker,
$-Y^\dagger K(g)^{-1}Y$ in the source notation of
[the circuit proof](ROTATIONS.md). Define $c_g$ as its normalized
trace. The [exact two-rail calculation](../two_rail_turn_20261219/EXACT.md)
and the [four-record variant](../d4_range3_20261219/BAND.md) give
$$
 R_g=c_g I+g^4\sum_{ij} T_{ij}(g)\,
            \alpha_i\otimes iP\alpha_j .
$$
Use $\alpha_i=Z_{<i}X_i$, $\beta_i=Z_{<i}Y_i$ and the cell parity
$P$. In four states the leading $T(0)$ is the matrix of the
four-record proof. In five it is $-8$ times the Gram matrix of
the two-rail calculation, since the source has two records of
unit weight. In both cases $T(g)=T(0)+O_n(g^2)$ and
$c_g-c_0=O_n(g^2)$, with $c_0=-S F_n$.

Write $X_g$ for the periodic spin Hamiltonian with the above
intercell term divided by $g^4$ after subtracting $c_g$,
and $i\sum_{i<n-1}\beta_i\beta_{i+1}$ inside each payload.
Write $a_g=\omega(\nu+c_g)$, an energy per cell. These definitions
use the entire order-$t^4$ calculation, with the spin-independent
parts at nonzero mixing included.

## Block decomposition

Record the positions and values of every nondata letter. Also
record the values of any data letters immediately before or after
an $AABB$ in four states, or immediately after an $AWA$ in five
states. These records give orthogonal blocks. In each block the
remaining data letters are independent bits. All complete neutral
markers and their positions are fixed by the records.

Call a cell good when it begins with a complete neutral marker,
has $n$ data bits immediately after it and the next complete
neutral marker begins exactly $b$ positions from its start. The
cell consists of the first marker and its $n$ payload bits.
Good cells are disjoint. No recorded guard lies in a good payload
because the required guards of the two flanking markers are
already inside those markers. Thus any operation on these payloads
preserves the block. Let $m_{\rm bad}$ count all sites outside
good cells. Let $X_g^{\rm cut}$ retain the internal term on
every good cell and intercell terms between consecutive good
cells, including across the cyclic seam when appropriate.

On the full rotated space the following lower bound holds with
the right side block diagonal:
$$
       \widetilde H\ge J a_g+\Delta X_g^{\rm cut}
                     +c\omega m_{\rm bad}-C\omega\xi L.          \tag{1}
$$
On the sum of all perfect blocks the compression differs in
operator norm from $J a_g+\Delta X_g$ on each of the $b$ copies
by at most $C\omega\xi L$, including any mixing of the copies.
In particular no sector restriction is assumed on the original
Hamiltonian.

## Proof

Follow the [local energy bookkeeping](COSTS.md) through the
high and medium payments, retaining the neutral spin dependence.
With $q^r\le t$ the costs of (6) of the rotation proof, its
unconditional tails, and the tail of the scalar return at
zero mixing are at most $C\omega\xi$ per site. The positive
margins still control
$$
           c\sum_j (Z_j+M_j+\omega J_j).
$$
Here $J_j$ is the local spacing witness, distinct from the
total cell count $J$. This controls a fixed multiple of
$\omega m_{\rm bad}$ on every string. Indeed a site with a
fixed sufficiently large neighbourhood free of all three
tests lies in a good cell, and each failure is in only a
fixed number of such neighbourhoods. The witness radius in
this count is independent of $r$.

Subtract the zero-mixing return from the finite-walk return
at each neutral source. The absolute norm of this difference
is at most $C g^2$ **independent of the walk cutoff** on its
neutral inputs and outputs at a specified source. To see this
in row as well as column sums, fix one input. Its two reached
tape lengths and spectator bits are fixed. For that column use
(2) of the rotation proof on just those tapes, summing the
twice differentiated geometric series. One derivative vanishes
by the species record. The same argument applies to a row
because the returned operator is Hermitian and restores the
neutral marker and both lengths. In particular no multiplicity
of different length choices is charged here. The beta term has
absolute norm $g^4$ per bond in the same units.

Whenever two consecutive good cells meet at a junction and
the surrounding calculation is locally neutral, the difference
just described is the perfect $R_g-R_0$ there up to $C q^r$.
The two heads cannot leave those neighbouring tapes. Similarly
the beta compression on a good payload gives its internal
term and never changes a required guard. Put these ideal
operators on the corresponding good cells in **all** blocks.
If a sufficiently enlarged local buffer is nonneutral, the
difference between this extension and the actual terms is
supported at a nearby high or medium defect on at least one
endpoint. Its norm is at most $P(r)\omega$ per center. The
one-sided payment from [COSTS.md](COSTS.md) costs at most
$P(r)\omega^2$ on the other end, within $C\omega\xi$. Two-sided
payments use a vanishing fraction of the strong margins. This
step does not use the much smaller spacing margin to pay for
a large buffer of radius $r$.

On the remaining locally neutral entries, the number of source
locations missing either of their two good cells is at most
$C m_{\rm bad}$ per configuration. Each such marker starts a
bad cell or follows an incorrect gap. There are also at most
$C m_{\rm bad}$ omitted internal beta bonds. Thus at these
locations the omitted differences have total absolute row
sum at most $C g^2 m_{\rm bad}$ in units of $\omega$. This
bound is pointwise on the configuration and gives a diagonal
form bound by equal payments. Inserting the uniform scalar
$(c_g-c_0)J$ instead of counting the retained junctions costs
at most the same order because at most a constant times
$m_{\rm bad}$ junctions are missing. Take $g$ sufficiently
small at fixed controls, absorbing these losses in half the
spacing and defect gain. The zero-mixing bulk term is
$-\kappa\omega L=J a_0$. This proves (1).

On perfect blocks the only discrepancies in the neutral
compression are the circuit and inverse tails. The upper and
lower operator estimates there follow directly from the absolute
row and column sums. Distinct perfect origins differ on a positive
density of marker indicators and cannot be joined by a local
term at the lengths used here.

## Verification

Analytic argument by Codex GPT-6, 2026-12-19. The separate
counts of fixed-width spacing witnesses and growing-radius
buffers are needed for the result with fixed nonzero $g$.
No independent review.
