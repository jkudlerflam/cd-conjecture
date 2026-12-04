# Independent audit of the eight-state fixed wall

December 4, 2026. **[Checked on fixed finite clusters.]** The four physical
wall transitions give the proposed source and pin both endpoints without
a separate endpoint field. The order $\lambda^2g^2$ coefficient agrees
with the shifted intercell hopping on every two-cell occupation state
at $n=1,2$. This audit uses the periodic wall-position sector, equal cells
with $n+2$ bulk sites, at least three cells on a ring for distinct junctions,
and $a=4$, $0<w\le1/2$, $D\ge1$. The exact word checks specialize to $w=1/2$,
$D=1$. [Bond and full derivation](../DERIVATION.md) ·
[Exact arithmetic output](checks.json)

## The endpoint and self-energy terms

In the sector with prescribed wall positions, let $C$ be the transition
from a single $P$ to $Q$ with the common factor $\sqrt{\lambda U}$
removed. On the left and right neighbours it acts as $L\otimes I+I\otimes R$,
where

$$
 L=|X_A\rangle\langle0|-|0\rangle\langle X_B|,
 \qquad R=|A\rangle\langle0|+|0\rangle\langle B|.
$$

The same-side contributions to $C^\dagger C$ are
$L^\dagger L=P_0+P_{X_B}$ and $R^\dagger R=P_0+P_B$.
On the four all-data flanks $00,01,10,11$, the vacuum diagonal of
$-C^\dagger C$ is respectively $-2,-1,-1,0$. Its only outgoing
two-head entry from these states is the vector
$-|X_A,B\rangle+|X_B,A\rangle$ from $00$. Including the $2\lambda$
energy per wall, every occupied endpoint costs $\lambda$ at first order.

For $g=t$, $\lambda=t^5$, $U=t^{-30}$, the order of interest is $t^{12}$.
On a fixed cluster the all-$P$ Schur complement has leading wall term
$-\lambda\sum_i C_i^\dagger C_i$. Acting twice to return to all $P$'s
requires reversing the same wall flip. At bounded spectral parameter the
inverse on the other wall space differs from $(UN_Q)^{-1}$ by
$O((1+\sqrt{\lambda U})/U^2)$ in norm. This follows from the resolvent
identity because $N_Q\ge1$ there. The resulting contribution to the low
block beyond the displayed wall term is $O(t^{35}+t^{45/2})$.

The gapped head sector receives $O(\lambda)$ diagonal and off-diagonal
terms from $-C^\dagger C$. Their first correction between two pair
sources is $O(\lambda^3)=O(t^{15})$. Inside the vacuum, the off-diagonal
between pinned and unpinned endpoint spaces is at most $O(\lambda^2)$.
Their energy separation is at least $\lambda-O(\lambda^2)$, so eliminating
occupied endpoints changes the pinned block by $O(\lambda^3)$. These
estimates justify $J=0$. A separate positive pin $J=t^3$ on occupied
wall flanks would also work on fixed clusters. Its effect on the
charged resolvent between two sources is $O(\lambda^2 J)=O(t^{13})$.
An order-one pin would require recalculating that resolvent.

The checker's isolated three-site Schur calculation keeps all 36 flank
states at finite $U$. At spectral parameter zero the central $Q$ disables
the rail switch, and the inverse is diagonal with entries
$(U+2\lambda+E_\ell+E_r)^{-1}$. At $t=1/4$ the largest absolute row sum
of the difference from $-\lambda C^\dagger C$ is below
$2.560\times10^{-13}\,t^{12}$. This finite test checks the high-wall
normalization. Constants in the cluster estimates above can grow with
cluster size.

## Word geometry and exact Fock test

Emitting at a junction removes the right zero of its left cell and the
left zero of its right cell. At $g=0$ head swaps preserve the sequence of
remaining data. The two sequences are $(0,b_0,\ldots,b_{n-1})$ and
$(b_0,\ldots,b_{n-1},0)$. A conversion that reads the bit immediately to
the right of the head consequently acts at positions $i+1$ and $i$,
respectively. Reversing the physical reading direction on both cells
shifts both indices together and preserves their unit difference.

The checker independently constructs each matrix from physical words
with a left $P$ switch, signed data and express walks, and a literal
$A\,1\leftrightarrow B\,0$ conversion. The unperturbed pair matrices
split by conserved tape and carrier species. The solves retain all
possible head positions, both rails and the unconsumed zero on each tape.
No parity gauge enters the word matrices.

Let $S$ insert the two oppositely signed charged words, $G$ be the
unperturbed inverse and $V$ the conversion with $g$ removed. The
checker evaluates $-S^tGS$, $(GS)^tV(GS)$ and
$-(VGS)^tG(VGS)$ over exact rationals. The first is scalar and the second
is zero. The third equals a scalar plus the Fock lift of the proposed
shifted hopping. For the comparison its transfer matrix is independently
obtained from the scalar-tree code. At $n=2$ the four interior orbitals
span 16 occupation states, giving 256 checked entries at each order.
This includes the fermionic sign when an occupied interior orbital lies
between the transferred bits. [Literal verifier](audit.py) ·
[Scalar transfer](../check_finite.py)

From the repository root, run the command below with Python, python-flint
and SymPy. The two exact examples together take a few seconds on the
research workstation.

~~~sh
python contrib/d8_wall_band_20261204/geometry/audit.py
~~~

An alternative geometry that consumes the outer letters of a $PPP$ block
would leave equal data tapes in its two-port return calculation. Its
elementary $PP\to X_A Q$ move on the right two letters can also replace
the middle marker. Thus it lacks the sitewise wall integrals used in this
audit. The fixed-wall result uses the shifted transfer throughout.

OpenAI Codex (GPT-6) carried out this independent calculation. The program
reuses the proposed scalar-tree transfer solely for comparison with the
literal-word result. Bulk sector selection, thermodynamic elimination
and microscopic conformal matching remain open.
