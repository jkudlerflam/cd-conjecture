# A seven-state trimer wall with aligned readout

December 7, 2026. **[Proved at leading order on finite compatible rings.]** For every integer $n\ge1$ there is a repeated Hermitian nearest-neighbour bond on exactly seven physical states whose selected limiting code has $n$ payload bits in $n+3$ sites. The leading quadratic symbol admits **exactly $n$ distinct simple Fermi pairs**. A scalar spacing calculation selects the target translates in the successive finite-ring low-energy reduction. The full finite-coupling Hamiltonian permits virtual changes of marker positions. The allowed perturbation size for microscopic finite-ring matching may depend on ring length.

## The repeated physical bond

Use the actual alphabet $0,1,A,B,X_A,X_B,W$. In the table $s=A,B$, $b=0,1$, $\sigma_A(b)=(-1)^b$, and $\sigma_B(b)=1$. Each listed transition includes its Hermitian conjugate.

| Input and output | Coefficient |
| --- | ---: |
| $s b\leftrightarrow b s$ | $-w\sigma_s(b)$ |
| $X_s b\leftrightarrow b X_s$ | $-\sigma_s(b)$ |
| $W s\leftrightarrow W X_s$ | $-1$ |
| $A1\leftrightarrow B0$ | $g$ |
| $sW\leftrightarrow Ws$ | $h$ |
| $WW\leftrightarrow X_A B$ | $+\lambda$ |
| $WW\leftrightarrow X_B A$ | $-\lambda$ |

Write $C=\{A,B,X_A,X_B\}$ and $P_x=|x\rangle\langle x|$. Add $U$ to every ordered $C C$ pair and to $AW,BW$. Add $+1$ to $WX_A,WX_B$. The one-site costs are $a=4$ on $A,B$, $a+D$ on $X_A,X_B$, $\lambda^2/U+\nu\tau$ on $W$, $-e\tau g^2$ on $1$, and zero on $0$. Split these costs equally between the two incident bonds. Use $0<w\le1/2$ and $D\ge1$. A convenient finite schedule is

$$
g=t,\quad h=t^{-3},\quad U=t^{-12},\quad\lambda=t^5,\qquad
\tau=\left(\frac{\lambda h}{2U}\right)^2=t^{28}/4 .
$$

The two exact global conserved quantities are the number of sites in $C\cup\{W\}$ and the additive charge with values $(0,2,-1,1,-1,1,0)$ in the displayed alphabet. The bond has 15 reversible transition supports (30 directed off-diagonal matrix units), 18 high-penalty diagonal two-site projectors, two termination projectors and six generically nonzero one-site projectors in this convention. The large penalty, fast bridge and very weak fields are a substantial microscopic hierarchy. [Literal table and finite transfer calculation](trimer.py)

## Two Schur reductions

On a fixed ring let $N$ be the headless span, $P$ the span with zero $CC$ and zero ordinary-$W$ penalties, and $Q=I-P$. Write $V$ for the signed unit pair source, $B$ for the unit bridge, and $U K$ for the penalized diagonal. $K\ge1$ on $Q$. The port sends every allowed headless source into $Q$. Its diagonal count there for a freshly emitted $X_s t'$ ($t'$ is the opposite ordinary species) is one plus the indicator of a $W$ immediately following the pair. Every bridge has its $sW$ end in $Q$. On eliminating $Q$ the neutral diagonal to leading order is $-\lambda^2 N V Q K^{-1} Q V N/U$. Both heads must be removed by the same bond here. The two orientations contribute equally. For a maximal run of $k\ge2$ consecutive markers bounded by data, its last pair contributes $-2\lambda^2/U$ and its other $k-2$ pairs each contribute $-\lambda^2/U$. The chemical term $+\lambda^2/U$ per $W$ cancels the run exactly and leaves a positive cost on each singleton. On an all-$W$ ring each pair has denominator $2U$ and the cancellation also holds.

The leading neutral-to-low-carrier matrix is $-\lambda h(P-N)B Q K^{-1} Q V N/U$. From a fresh $X_s t'$ only $t'W\to Wt'$ can use this bridge to reach $P$. It does so exactly when the emitting pair has one trailing marker in its run. The new local word is $X_s Wt'$ in place of the last three markers. Thus every run of length at least three has precisely one effective junction with source proportional to

$$
|X_A W B\rangle-|X_B W A\rangle ,
$$

of magnitude $\lambda h/(2U)$. A run of two has none. Individual ordinary or express hops out of a high source have size at most one. Their contribution to this source is smaller by $O(1/h)$.

More explicitly, the high resolvent differs from $QK^{-1}Q/U$ by $O(h/U^2)$ at bounded energy on a fixed ring. Its neutral diagonal error is $O(\lambda^2 h/U^2)$. The error in the effective neutral-to-carrier map is $O(\lambda/U+\lambda h^2/U^2)$, and the low-carrier block has error $O(h^2/U)$. The unperturbed low-carrier block preserves the marker positions and the number of heads in each interval. It has a positive gap by a row sum per head of at most $2+1+|g|$ against diagonal at least 4. The induced change upon eliminating this block, including the first high-resolvent error, is $O(\tau[h^{-1}+h^2/U])=o(\tau g^2)$. The weak diagonal fields and the vanishing cluster energy in the carrier resolvent give higher-order terms on this schedule. All norm constants here can depend on the ring. These estimates include virtual masks outside the proposed code.

After an effective emission, the surviving central $W$ separates the two head-containing intervals. If at least three markers remain, those two intervals share only that separator. To absorb both heads, an effective return must use that same $W$ and repopulate its two adjacent sites with $W$. Thus the entire order-$\tau$ operator, including its conversion expansion, preserves each original neutral marker mask in this regime. Small total marker sectors are considered separately for scalar selection. At finite $U$ these are perturbative statements about the effective operator.

## The two active carriers on the selected pattern

In a periodic neutral word with $n$ data between successive $WWW$ runs, an effective emission leaves one charged head and $n$ ordered data in each adjacent interval. Number sites of the moving head by the number of data preceding it. The express rail has positions $X_0,\ldots,X_n$. The ordinary rail has $D_0,\ldots,D_{n-1}$ because $D_n$ would give $sW$. The switch connects $D_0$ to $X_0$, and the termination gives $+1$ at $X_0$. Both legs have the identical scalar tree $H_n$ with diagonals $a$ and $a+D$, ordinary hopping $-w$, express hopping $-1$ and switch $-1$. The source is $X_n$ on the left and $D_0$ on the right. Both read the same logical bit $i$ at $D_i$, $0\le i<n$.

For species $A$ or $X_A$, multiply each physical word by the parity of the occupied data preceding that head. The walks become the real negative weights of the scalar tree, and $A\to B$ at a conversion acts as the local ordered-data annihilator. The left express $A$ source carries the parity of the full left tape. At $g^0$ the pair return is scalar, and one species conversion cannot return either source orientation. At $g^2$ the two same-cell orientations have equal amplitudes and their symmetric kernels multiply complementary fermionic orderings, giving a scalar by the anticommutator. One conversion on each side gives the intercell Jordan–Wigner parity and a number-conserving hop. The global sign of the real hopping can equivalently be changed by a cell momentum shift. The positive carrier gap makes the resolvent Taylor remainder $O(\tau |g|^3)$ on each fixed ring. This derivation holds on the whole occupation code. It uses the same signed source argument as the [eight-state calculation](../d8_wall_band_20261204/DERIVATION.md), now with the explicitly reconstructed trimer tree and equal bit indices.

With $R=(H_n\otimes I+I\otimes H_n)^{-1}$, $x=R|X_n,D_0\rangle$, $\Pi_i=|D_i\rangle\langle D_i|$, put $u_i=(\Pi_i\otimes I)x$ and $v_i=(I\otimes\Pi_i)x$. Up to a scalar and the stated conventional sign the order-$\tau g^2$ symbol is

$$
T_{ij}=-2u_i^tRv_j,\qquad H(k)=e^{ik}T+e^{-ik}T^t-eI .
$$

## Exactly $n$ pairs for finite carrier parameters

Put $A_n=aI-w\,\mathrm{Adj}(P_n)$ on the ordinary rail. For the terminating express path $C_D$ of size $n+1$, endpoint expansion of the resolvent gives

$$
[(z+H_n)^{-1}]_{X_n,D_i}
=\frac{[(z+H_n)^{-1}]_{D_0,D_i}}{\det(z+C_D)} .
$$

The cofactor is one, including with the $+1$ at $X_0$. The two orders of the two conversion insertions give the heat inner product of the two return convolutions. This follows equivalently by differentiating the pair endpoint resolvent with independent potentials on $D_i$ of the first path and $D_j$ of the second. Therefore at each fixed $n,w$,

$$
-D^{2(n+1)}T\longrightarrow\Gamma,\qquad
\Gamma_{ij}=\int_0^\infty f_i(t)f_j(t)\,dt,\qquad
f_i=(e^{-\cdot A_n})_{0i}*(e^{-\cdot A_n})_{i0}.
$$

On the imaginary axis the normalized express filter is uniformly bounded for large $D$ and tends pointwise to one. The ordinary block tends to $(z+A_n)^{-1}$ by its Schur complement. Uniform positive gaps and resolvent decay $O((1+|\operatorname{Im}z|)^{-1})$ give dominated convergence for the product of squared transfer functions. The shortest walk gives $f_i(t)=w^{2i}t^{2i+1}/(2i+1)!+O(t^{2i+2})$ at fixed parameters, so the Gram is strictly positive definite.

To ensure simple eigenvalues, choose $w$ small at fixed $n$. With $E_{ii}=(w/(2a))^{2i}$, the same walk expansion yields

$$
\Gamma=(2a)^{-3}E[C+O_n(w^2)]E,
\qquad C_{ij}=\frac{(2i+2j+2)!}{(2i+1)!(2j+1)!}.
$$

After positive row and column scaling, $C$ is the moment Gram of $1,x^2,\ldots,x^{2n-2}$ against $x^2e^{-x}dx$, hence is positive definite. Bounding the bracket above and below by constant multiples of the identity and applying the min-max principle shows that successive eigenvalues of $\Gamma$ have orders $w^{4i}$. They are simple at sufficiently small nonzero $w$. Choose $0<e_*<2\lambda_{\min}(\Gamma)$ and set $e=D^{-2(n+1)}e_*$. The rescaled limiting determinant has two simple roots for each eigenvalue of $\Gamma$, all separated. Coefficient convergence is also $C^1$ in $k$, so these roots persist for sufficiently large **finite** $D$. The degree-$2n$ bound excludes any extra root. Reality gives reciprocal pairs. In particular all opposite-pair sums are zero for this real schedule. A physical imaginary exchange changes the symbol and needs its own all-size separation proof.

Choose $D$ large enough for this band test and the [finite-ring scalar selector](wall_device/SELECTOR_AUDIT.md). All carrier parameters, the wall chemical potential and the weak-field prescription depend on the chosen $n$, independently of ring length. The scalar selector orders limiting masks on sufficiently long compatible finite rings. Its finite-$t$ accuracy and the microscopic interacting infrared theory require additional control if ring length tends to infinity at fixed $t$.
