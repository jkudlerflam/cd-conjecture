# The complete gap law for diagonalizable equal-modulus transfers

## Physical result

**[Proved]** On $L$ qubits take the one-site translation-invariant
Hermitian nearest-neighbour sum of the rank-one positive terms
specified by a nonzero two-qubit bra $f$. Suppose the projective
transfer solving $f(x\otimes T x)=0$ is invertible, diagonalizable
and has two eigenvalues of the same modulus. Let $u$ be their
ratio, in either order. With the smallest **strictly positive**
eigenvalue as gap, uniformly for $L\ge3$,
$$
 \begin{array}{ll}
 \operatorname{gap}_{\rm open}\asymp L^{-2}, & \dim\ker=L+1,\\[2mm]
 \operatorname{gap}_{\rm ring}\asymp L^{-2}, & \dim\ker=L+1
                            \quad(u^L=1),\\[2mm]
 \operatorname{gap}_{\rm ring}\asymp |1-u^L|^2 L^{-2}, &
                \dim\ker=2 \quad(u^L\ne1).
 \end{array}                                                     \tag{1}
$$
Constants can depend on the fixed bond. In fact in the normalization
below they are uniform for $|v|\le R$ and all phases, with **no**
Diophantine condition. This includes irrational angles and extends
the [finite-period calculation](../qubit_parent_gap_20261218/README.md).
A nondiagonalizable transfer is outside the hypotheses and has
[a different law](../qubit_jordan_20261218/README.md).

To put the bra in the required form, choose a unitary basis with
one eigenline first. Write $f=(0,-b,a,c)$. The transfer is
proportional to $\left(\begin{smallmatrix}b&-c\\0&a\end{smallmatrix}\right)$
with $ab\ne0$. Set $u=a/b$ and $v=c/(b-a)$, using $v=0$ if
$a=b$, when diagonalizability forces $c=0$. Divide $f$ by $a$,
restoring the factor $|a|^2$ on energies at the end. Thus
$$
                   f=(0,-u^{-1},1,v(u^{-1}-1)).
$$
The two-dimensional kernel on a nonclosing ring is the span of
the two product powers of $(1,0)$ and $(v,1)$.

## 1. Long rows without a length-dependent loss

For a forward arc of $d$ bonds with endpoints $i,l$ and no
repeated sites define a contraction on amplitudes of occupied
sets, $S$ omitting the endpoints,
$$
 H_{il}^{(d)}(S)=(x_{Si}-v x_{Sil})-u^{-d}(x_{Sl}-v x_{Sil}).
$$
At $d=1$ these are precisely the physical rows. In coordinates
on an unwrapped arc put $x_T=(\prod_{j\in T} u^j)y_T$, leaving
sites outside the arc unchanged. Up to a phase the row becomes
$$
 F_{il}(S)=y_{Si}-y_{Sl}+\beta_{il}y_{Sil},
       \qquad \beta_{il}=z_i-z_l,\quad z_j=v u^j .
$$
Use the same gauge for all subarcs, including for spectator
indices. Write $A_{il}$ for its Euclidean norm over all $S$.
For an interior point $j$ and $S$ omitting all three sites,
$$
 \begin{aligned}
 F_{il}(S)&=F_{ij}(S)+F_{jl}(S)
             +\beta_{jl} F_{ij}(Sl)-\beta_{ij} F_{jl}(Si),\\
 F_{il}(Sj)&=F_{ij}(Sl)+F_{jl}(Si).
 \end{aligned}
$$
Expansion uses just $\beta_{il}=\beta_{ij}+\beta_{jl}$.
Apply the triangle inequality on the two outputs together.
Each child's two components undergo a triangular shear, so
$$
 A_{il}\le(1+|\beta_{jl}|) A_{ij}+(1+|\beta_{ij}|) A_{jl}.       \tag{2}
$$

We claim that there is always a splitting tree down to unit
bonds such that on **every** path the sum of the *sibling*
chords $|1-u^s|$, with $s$ the sibling length, is bounded by
an absolute constant. It follows by (2) that
$$
 A_{il}\le e^{C|v|}\sum_{j=i}^{l-1} A_{j,j+1}.                   \tag{3}
$$
Equal bisections at every scale need not give this estimate.

### Construct the tree

For $u=1$ the claim is immediate. Otherwise let
$u=e^{\pm 2\pi i\alpha}$ with $0<\alpha\le1/2$. Use the continued
fraction denominators $q_{-1}=0,q_0=1$,
$q_{h+1}=a_{h+1}q_h+q_{h-1}$, stopping at an exact denominator
if rational. They satisfy
$$
 |1-u^{q_h}|\le 2\pi/q_{h+1},\qquad \sum_h1/q_h\le C .
$$
For the first inequality, the corresponding numerators start
at $p_{-1}=1,p_0=0$ with the same recursion and adjacent
determinant of magnitude one. Substituting the next complete
quotient $x\ge a_{h+1}$ gives
$\alpha=(p_h x+p_{h-1})/(q_h x+q_{h-1})$, yielding
$|q_h\alpha-p_h|\le1/q_{h+1}$. A last exact denominator has
zero chord. The second bound follows by at least doubling
every two steps.

Build $q_{h+1}$ from $a_{h+1}$ adjacent copies of $q_h$ and,
if present, a final $q_{h-1}$. Split off the latter and group
the copies by a binary tree. On a path through the copies
the sibling groups are disjoint. A group of $k$ copies costs
at most $2\pi k/q_{h+1}$ by telescoping. Their total is at
most $2\pi/q_h$. The last $q_{h-1}$ costs at most $2\pi/q_h$.
A path through that last block pays just the combined chord of
the copies at this join. Thus the cost before descending to a
smaller denominator is at most $4\pi/q_h$, summable uniformly.

For arbitrary length use greedy division in descending $q_h$.
The number of copies of $q_h$ is at most $a_{h+1}$, except
for a final exact denominator where any multiple costs zero.
Group equal copies first, and concatenate the nonempty groups
**from largest denominator to smallest**, each time merging
the whole accumulated prefix with the next group. A path
pays at most two for the one older prefix at its own join.
All later sibling groups together cost at most $\sum_h 2\pi/q_h$.
Within its own group and denominator the preceding bounds apply.
This proves (3), including arbitrarily large partial quotients.

## 2. Open chains and closing rings

For the open chain apply the single gauge on $1,\ldots,L$.
Squaring (3) by Cauchy–Schwarz and summing over all pairs gives
the [complete comparison](README.md) with
$$
                    K_L\le e^{C|v|}L^3 H_{\rm open}.
$$
The kernel agrees by the adjacent constraints. The linear gap
of $K_L$ proves the lower bound. When $u^L=1$ the same change
of basis works around the seam, so the kernel stays unchanged
and the ring has at least the open gap.

For either upper bound take single amplitudes $y_j=e^{2\pi i j/L}/\sqrt L$
in these coordinates and zero elsewhere. The energy is at most
$4\sin^2(\pi/L)$. As in the complete graph proof, testing the
vacuum outputs of all pair rows shows that removing the ground
projection retains norm at least $\sqrt L/(\sqrt L+2|v|)$.
This proves the first two cases.

## 3. Nonclosing rings

Use both orientations of each pair, with complementary arc
lengths $d,L-d$. Work in the original coordinates. For each
spectator set write $X=x_{Si}-v x_{Sil}$,
$Y=x_{Sl}-v x_{Sil}$. The two contractions are
$X-u^{-d}Y$, $Y-u^{-(L-d)}X$. Their coefficient matrix has
norm at most two and determinant of magnitude $\delta=|1-u^L|$.
Hence their squared norms together control
$\delta^2(|X|^2+|Y|^2)/4$. Summing (3) on the two arcs gives
$$
 \delta^2 D_L\le C_R L^3 H_{\rm ring},\quad
 \langle x,D_L x\rangle=\sum_{i\ne j,S}|x_{Si}-v x_{Sij}|^2.   \tag{4}
$$
The displayed sum is over ordered distinct sites and sets
omitting them. It has exactly the ring kernel by the two
orientations and the nearest rows.

The operator $D_L$ commutes with permutations. Outside complete
symmetry the bound $|X|^2+|Y|^2\ge |X-Y|^2/2$ gives a gap
at least $L/2$ by the complete swap sum. On the symmetric
subspace the ordered contractions give $D_L=B^*B$ with
$B=a_0 a_1-v a_1^2$ in the normalized two-mode boson
representation. There are $L(L-1)$ contractions each with
normalization $1/\sqrt{L(L-1)}$. The commutator is
$$
 [B,B^*]=a_1^*a_1+(a_0-2v a_1)^*(a_0-2v a_1)+1+2|v|^2.
$$
Thus $BB^*$ on degree $L-2$ is bounded below by $c_R L$.
The map $B$ is onto with two-dimensional kernel, already
spanned by the stated product powers. This proves the gap
lower bound from (4).

For the upper bound take the single-occupation plane wave
$x_j=e^{ikj}/\sqrt L$ at a ring momentum $k$ closest to
$\arg u$. Its energy is at most $C\delta^2/L^2$ by comparing
angle and chord on $[-\pi,\pi]$. Nonzero momentum gives
orthogonality to the kernel. If $k=0$, the trial has no
vacuum component and its overlap squared with the normalized
nonvacuum part of $(v,1)^{\otimes L}$ is the probability of
one success in a binomial law conditioned on at least one,
with probability $1/(1+|v|^2)$ per trial. This is bounded away
from one uniformly at fixed $R$ for $L\ge3$, by comparing the
two-success and one-success masses (zero overlap at $v=0$).
Removing the kernel again gives the required upper bound.

## Consequences and checks

An irrational phase has no closing length. Along good rational
approximants with $\|L\alpha\|\lesssim L^{-1}$ its ring gap
is at most of order $L^{-4}$, while on lengths with the phase
away from closure it is of order $L^{-2}$. A Liouville angle
has subsequences smaller than every fixed inverse power.
These resonances do not imply a large Virasoro central charge.

Codex (GPT-6), 2026-12-19. Analytic proof and self-checks,
no independent review. Run `python3 local.py` here with NumPy
(under one second). It tests the physical kernel counts and
positive gaps on open and periodic chains through nine sites,
including the nonorthogonal eigenline case near a rational
phase. The splitting recursion also checks path costs through
length $10^{30}+123$ on four rational inputs including large
partial quotients. [Output](local.txt).
