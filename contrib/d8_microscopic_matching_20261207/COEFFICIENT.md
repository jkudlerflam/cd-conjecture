# Exact payload charge and a two-cell coefficient

December 7, 2026. **[Proved.]** In the prescribed periodic sector, with
$n$ interior bits, $m=n+2$ bulk sites per cell and at least three cells,
the pinned pair return has an exactly conserved payload number. The
order-$\lambda^2g^2$ junction coefficient is quadratic plus the scalar
given below. For $n=2$ the next coefficient, at $\lambda^2g^4=t^{14}$,
has a nonzero connected density matrix element in the same pinned basis.
The finite certificate uses the unit express termination on the literal
eight-letter bond. [Bond](../d8_wall_band_20261204/bond.py) ·
[Chiral term](../d8_wall_band_20261204/chirality/certify_chiral.py) ·
[Original pair derivation](../d8_wall_band_20261204/DERIVATION.md)

## Exact microscopic symmetry

Write $\mathcal Q=\sum_x q_x$ with the diagonal charges

| Letter | $0$ | $1$ | $A$ | $B$ | $X_A$ | $X_B$ | $P$ | $Q$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $q_x$ | 0 | 2 | $-1$ | 1 | $-1$ | 1 | 0 | 1 |

Every exchange, species switch, conversion and $P\leftrightarrow Q$
transition preserves the sum on its two sites. The oriented data exchange
preserves that sum for either sign of its imaginary coefficient. The
diagonal termination, wall potential and data field commute with it.
Indeed the most general translation-invariant additive diagonal charge
for the displayed rules has free $q_0,q_P,\delta=q_Q-q_P$.
The wall flips and switches force $q_A=q_{X_A}=q_0-\delta$,
$q_B=q_{X_B}=q_0+\delta$, and conversion gives $q_1=q_0+2\delta$.
Setting $q_0=q_P=0,\delta=1$ yields the table.

On an all-$P$, carrier-free, zero-endpoint word, $\mathcal Q=2N$ for
the interior occupation $N$. Thus $e^{i\theta\mathcal Q/2}$ is
$2\pi$-periodic in the even-charge sector containing all pinned words.
All local projections, reduced inverses and anti-Hermitian generators of
the normal form can commute with total charge. Any matrix element between
pinned words of different $N$ vanishes, including virtual histories
through excited endpoints, carriers and $Q$ walls. An endpoint exchange
can move a payload occupation out of the code before the return.
The microscopic data field counts $1$ letters and obeys

$$
\mathcal Q/2-N_1=(N_B+N_{X_B}-N_A-N_{X_A}+N_Q)/2 .
$$

An ensemble chemical potential for the conserved charge couples to
$\mathcal Q/2$ in payload units. The two field operators agree on the code.

## Junction scalar, sign and first interaction

Let $K_0$ be the $g=0$ two-carrier Hamiltonian of the two flanking cells,
$R=K_0^{-1}$ and $V$ the sum of their physical unit conversions.
$S$ creates the pair from the pinned code. The word $00$ at the wall
has $-C^\dagger C$ coefficients $-2$ on itself, $-1$ on $X_A,B$ and
$+1$ on $X_B,A$, where $C$ is the physical $P\to Q$ map. Only the
last two entries go into $S$. Each summand of $S$ has one $A$-species
carrier. The parity of the number of $A,X_A$ is preserved by $R$
and flipped by $V$. Hence the pair return
$-S^\dagger(K_0+gV)^{-1}S$ is even in $g$. At $|g|<1$ its power series
converges, using $\|R\|\le1/2$, $\|V\|\le2$ for the specified rails.
The zero and second coefficients are $-S^\dagger R S$ and
$-(VRS)^\dagger R(VRS)$.

Use the real one-carrier tree $h$ with ordinary states $D_j$ and express
states $X_j$, $0\le j<m$. Its on-site diagonals are $a$ and $a+D$,
with the termination added at $X_0$. The walking edges are $-w,-1$,
and the switch edge $D_0,X_0$ is $-1$. Set

$$
G=(h\otimes I+I\otimes h)^{-1},\quad p=|X_{m-1},D_0\rangle,\quad
x=Gp,\quad \Pi_j=|D_j\rangle\langle D_j|,
\quad l_j=(\Pi_j\otimes I)x,\quad r_j=(I\otimes\Pi_j)x .
$$

The scalar junction coefficients at $g^0,g^2$ and the hopping matrix
in the pinned Fock basis are

$$
 k_0=-2p^{\mathsf T}x,\qquad
 k_2=-\sum_{j=0}^{m-2}(l_j^{\mathsf T}G l_j+r_j^{\mathsf T}G r_j),
 \qquad T_{ij}=-2l_{i+1}^{\mathsf T}G r_j\quad(0\le i,j<n).
$$

To obtain $k_2$, take the empty word on both cells. Only $B0\to A1$
can convert. The resulting one bit records its cell and ordered-data
index. Distinct records are orthogonal and remain so under $R$.
This includes the unconsumed leftmost zero on the left and rightmost
zero on the right, which accounts for both endpoint contributions to
the scalar. On an arbitrary payload, the left $X_A$ source acquires
the left payload parity in the walk gauge. For two conversions on the
same cell the complementary source orientations pair $c_i^\dagger c_j$
and $c_i c_j^\dagger$ with the same real symmetric kernel.
Their sum contracts to the scalar by the anticommutator. For opposite
cells the left parity gives the Jordan–Wigner string. The two time
orders and the source signs give the $T_{ij}$ above multiplying
$c_{x,i}^\dagger c_{x+1,j}+\mathrm{h.c.}$ The unconsumed zeros have
ordered indices 0 on the left and $m-2$ on the right. The interior
orbitals consequently convert at $i+1$ on the left and at $j$ on
the right. [All-occupations derivation](../d8_wall_band_20261204/DERIVATION.md)

## An exact two-bit member

**[Proved by exact finite calculation.]** Take $n=2$, $a=4$, $w=1/2$,
$D=64$, unit left termination, $u=10^{-6}|T_{00}|$,
$\chi=101u/100$. The test constructs the signed one-carrier matrices
from the physical $64\times64$ bond at $\lambda=0$, subtracting its
$g=0$ matrix from its $g=1$ matrix for the conversion. The $P\to Q$
source comes separately from the two flanking physical bonds at
$\sqrt{\lambda U}=1$. These calls use exactly representable dyadic
test weights. All inverses, contractions and comparisons use rational
arithmetic. The zero-conversion inverse splits into $64\times64$ blocks
by each carrier's species and ordered data in the $16{,}384$-dimensional
pair space. The physical contraction never gauges away a walk sign.

For all $256$ matrix entries of the $16$ pinned two-cell words, the
word result agrees exactly with $k_0 I$, zero and $k_2 I$ plus the
Fock lift of $T$ at the successive orders $g^0,g^1,g^2$. The test
also projects the weak field and the imaginary exchange directly,
including all bonds touching the endpoints, and checks the sign of
every projected swap. To the indicated precision,

$$
k_0=-0.02778729863,\qquad k_2=-2.683623310\,10^{-6},\qquad
T=-10^{-20}\begin{pmatrix}5.487003368&0.137255762\\
0.031797559&0.001402172\end{pmatrix}.
$$

The exact rational values and a digest of the complete junction
coefficient with both adjacent cells' controls appear in the JSON.
In a ring those one-cell controls are included once per cell.
At cell momenta $0,\pi$ the normalized one-body symbols are negative
and positive definite, respectively, by the exact first principal
minor and determinant. For the quartic phase polynomial, the verifier
reduces $i$ to $469$ modulo $1009$. The monic polynomial there is
$1+245z+970z^2+662z^3+z^4$. The symmetric square of the companion
has a degree-ten squarefree characteristic polynomial modulo $1009$,
so all ten unordered algebraic products, including doubles, are distinct
in characteristic zero. Inertia forces two simple Fermi points per
half circle, exhausting the four roots. This is a certificate for the
leading symbol at the very same controls.
[Exact finite data](coefficient_check.json) · [Verifier](coefficient_check.py)

At order $g^4$ the pair return gives $H_4=-(VRVR S)^\dagger R(VRVR S)$.
Write $d_b=\langle b|H_4|b\rangle$ with bits ordered
$(L_0,L_1,R_0,R_1)$. The rational contraction gives

$$
d_{1010}-d_{1000}-d_{0010}+d_{0000}
\simeq 7.2485824052\,10^{-21},
\qquad d_{1010}-d_{1000}-d_{0010}+d_{0000}\equiv851\pmod{1009}.
$$

A scalar plus a one-body operator has vanishing connected diagonal
difference. Every other junction on a ring with at least three cells
meets at most one of the two varied bits and cancels in this difference.
The three-port terms start at $\lambda^3=t^{15}$, after
$\lambda^2g^4=t^{14}$. The endpoint rotation changes no
order-$\lambda^2$ pinned matrix elements and the upper-wall remainder
is $O(t^{35/2})$ for these controls. Thus this nonzero coefficient
is an interaction in the specified normal-form basis. It preserves
payload number.

## Reproduction and provenance

From this directory, the following replays the certificate in about
0.8 seconds on the local Apple Silicon machine. It uses Python with
python-flint 0.9.0, NumPy and the parent physical-bond modules.

```sh
python3 -B coefficient_check.py --output /tmp/d8-microscopic-coefficient.json
cmp /tmp/d8-microscopic-coefficient.json coefficient_check.json
```

OpenAI Codex researcher `/root/coefficient`, launched as
`gpt-6.2-astra` with `max` reasoning, derived the charge and scalar
formulas, implemented the word replay and obtained the connected
fourth coefficient. The normal-form researcher checked its order and
basis qualifications. The independent auditor replayed the JSON and
obtained the same fourth-order residue $851$ by a scalar-tree calculation
modulo $1009$. The auditor also checked the closing Jordan–Wigner sign
$(-1)^{N-1}$ over all $384$ allowed intercell moves on a three-cell ring.
These calculations ran locally. This worker submitted no Typhon jobs.
[Independent checks](audit_check.py)
