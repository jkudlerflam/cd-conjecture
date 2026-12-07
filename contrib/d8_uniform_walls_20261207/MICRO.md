# A microscopic cut bound by local repair

December 7, 2026. **[Proved.]** Fix the repeated eight-state bond with the positive unit express termination, $a=4$, $0<w\le1$, $D\ge1$, and controls satisfying the scalar selector inequality at $M=n+2$. Either the original scalar bounds or their sharpened versions suffice. Take $g=t$, $\lambda=t^5$, $U=t^{-30}$. Allow a fixed coefficient $u=-e$ for the field on a one bit, and a fixed $\chi$ for the imaginary exchange $i\chi(|10\rangle\langle01|-|01\rangle\langle10|)$, both in units of $\tau=\lambda^2g^2$. The real model sets $\chi=0$. For some $t_0>0$ and $L_0<\infty$ depending only on these controls, every $0<t\le t_0$ selects precisely the translates of the target wall pattern as minimizing wall sectors on every compatible ring $L\ge L_0$. The estimate compares the bottom of each entire sector, over all charges. It allows a gapless spectrum within the minimizing sector. Interacting infrared identification remains open. [Physical bond](../d8_wall_band_20261204/bond.py) · [Original selector](../d8_wall_band_20261204/SELECTOR.md) · [Sharpened selector](../small_d_campaign_20261207/SCALAR_COST.md) · [Physical chiral control](../d8_wall_band_20261204/chirality/README.md)

Here is a proof by finite local changes of basis on the full Hilbert space. All tails are kept. The final comparison subtracts only their contributions at cuts and in cells being replaced. Constants below give one explicit, conservative choice. There is no cluster-size cutoff on a wrong interval.

## Cell convention and upper wall rotation

For $J\ge1$ fixed walls let cell $i$ consist of its left wall and the following $m_i\ge0$ bulk sites. Indices are cyclic. The two diagonal wall energies common to $P,Q$ are $2\lambda+\nu\lambda^2$. Write $H_c=\sum_i h_i^{c}$ for the carrier onsite and walking terms, the $P$ switch and termination, and the conversion with its actual $g$. Each acts within one cell. Set $N=\sum_i |Q_i\rangle\langle Q_i|$ and $H_0=UN+H_c=\sum_i h_i$. Let $P_i$ project onto an all-data word with wall $P$, and $q_i=1-P_i$. There is no constraint on its endpoint bits yet. Let $Z_i\le P_i$ require every available endpoint to be zero, and $p_i=P_i-Z_i$. Define $d_i$ on $P_i$ as the number of occupied flanks of this cell, and as zero on $q_i$. Both flanks use the same bit at $m_i=1$, with weight two. At $m_i=0$, $Z_i=P_i$ and $d_i=0$. The all-zero word with wall $P$ always belongs to $Z_i$.

For $|g|\le1/2$, $U\ge1$, we have $h_iP_i=0$, $h_i\ge\Delta q_i$ with $\Delta=1/2$, and $d_i\ge p_i$. Indeed the carrier number is conserved by $H_c$, and the absolute off-diagonal row sum per carrier is at most $2+1+|g|$. The express termination is nonnegative. This proves the gap for every $m_i$ and carrier count, also with a $Q$ wall that disables the switch. The norm of $h_i$ can grow with both $U$ and $m_i$.

Temporarily keep the weak field and exchange only on $m_i=M$. An exchange needs two consecutive bulk data letters. Define $\alpha=|u|+|\chi|$ and $\beta=\max(-u,0)+|\chi|$. Restoring these terms on wrong cells can lower their bottom energy by at most $\beta\tau\sum_{m_i\ne M}m_i$. The retained physical perturbation $F$ is supported on single cells with norm per cell at most $M\alpha\tau$.

Use a decomposition into connected cell intervals and the size-independent interaction norm $\|O\|_0=\sup_i\sum_{X\ni i}\|O_X\|$. Terms on a ring retain their generating cell edges, including the closing edge. Multiple labels on the same interval can be kept separately. For bounds, any label crossing a given edge includes its two endpoints. At $J=1,2$ coincident endpoint labels only lower the support size.

Let $C=\sum_j c_j$, where $c_j=|Q_j\rangle\langle P_j|$ times the sum of its available physical flank maps $L,R$ from the [bond derivation](../d8_wall_band_20261204/DERIVATION.md). A missing flank contributes zero. Give $c_j$ and its adjoint the edge $(j-1,j)$ and both cell labels even if it acts on a single surviving flank. Keep this prospective edge in every descendant. This convention makes cutting independent of whether the other flank exists beyond the cut. Put $A=C-C^\dagger$, $V=C+C^\dagger$, $x=\sqrt{\lambda/U}$. The terms of $A,V$ have range at most two cells, with $\|A\|_0,\|V\|_0\le4$, since each flank map has norm one. With $\operatorname{ad}_A B=[A,B]$, we have $[A,N]=-V$. The exact identity

$$
\frac{d}{dy} e^{y\operatorname{ad}_A}(N+yV)
 = y e^{y\operatorname{ad}_A}[A,V]
$$

rotates $UN+\sqrt{\lambda U}\,V$ to $UN+\lambda[C,C^\dagger]$ plus the remainder

$$
 U\int_0^x y\int_0^y e^{u\operatorname{ad}_A}[A,[A,V]]\,du\,dy.
$$

The other change to the bare carrier Hamiltonian is $\int_0^x e^{u\operatorname{ad}_A}[A,H_c]du$. The input $[A,H_c]$ has range at most two cells and norm at most $16(a+D)+384$. A generator at one wall meets at most two bulk onsite terms of norm $a+D$ and four physical bonds of norm at most 12. Its norm is at most two and at most two generating walls use the same cell. Physical multiplicities are covered once the ring has at least three physical sites. This is the only place where the physical locality of the bare walking Hamiltonian is needed for the upper rotation. Replacing this commutator by an estimate involving $\|h_i\|$ would lose uniformity.

The retained first coefficient is

$$
 V_1=2\sum_j I_j+[C,C^\dagger],\qquad \|V_1\|_0\le v=66,
 \qquad \operatorname{range}(V_1)\le3.
$$

Here $I_j$ denotes the wall count with its singleton cell label. In $[C,C^\dagger]$ keep each $[c_j,c_j^\dagger]$ together. Group each $[c_i,c_j^\dagger]$ with its adjoint as one Hermitian interaction on the union of their labelled edges. For range bounds, $\|[Y,T]\|_0\le2(r_Y+r_T)\|Y\|_0\|T\|_0$ follows by summing overlapping supports, first with the marked cell in $Y$, then in $T$. Thus $\|[A,V]\|_0\le128$ and $\|[A,[A,V]]\|_0\le5120$. The cross terms in $[C,C^\dagger]$ conserve $N$ and annihilate the all-$P$ wall subspace on both sides. On all $P$ walls this coefficient reduces to minus the sum of the squared individual emission maps.

## Two local carrier rotations and one endpoint rotation

For an interval $X$ set $P_X=\prod_{i\in X}P_i$, $Z_X=\prod_{i\in X}Z_i$, $h_X=\sum_{i\in X}h_i$. With $R_X=(1-P_X)h_X^{-1}(1-P_X)$ denoting the reduced inverse, define

$$
 \mathcal L_X T=R_X T P_X-P_X T R_X,\qquad
 \mathcal D_XT=P_X T P_X+(1-P_X)T(1-P_X).
$$

Apply these maps term by term without shrinking support labels. For Hermitian inputs, $\|\mathcal L_XT\|\le\|T\|/\Delta$, $\|\mathcal D_XT\|\le\|T\|$, and $[\mathcal L_X T,H_0]=-(T-\mathcal D_XT)$. These identities use only excitation energies above the cell vacuum.

Consider $H_0+zV_1$ as a formal polynomial at fixed $g,U$. First conjugate by $\exp(zS_1)$ with $S_1=\mathcal L V_1$. The first coefficient becomes $T_1=\mathcal D V_1$, and the second is

$$
 W_2=[S_1,(V_1+\mathcal D V_1)/2].
$$

Conjugating next by $\exp(z^2 S_2)$, $S_2=\mathcal L W_2$, makes the second coefficient $T_2=\mathcal D W_2$. Set

$$
 s_1=v/\Delta,\quad w_2=12s_1v,\quad s_2=w_2/\Delta.
$$

These bound $\|S_1\|_0,\|W_2\|_0,\|S_2\|_0$, respectively. Both second-degree objects have range at most five cells. All terms in the commutators used for projection can be taken Hermitian by splitting the original $V_1$ into Hermitian terms. In particular group conjugate cross-wall contributions on their union.

The data block of $T_1$ counts occupied and missing flanks. Write it on the full space as

$$
 T_1=2N_0 I+\sum_i d_i+\sum_X A_X,\qquad A_XP_X=P_XA_X=0,
$$

where $N_0=\#\{i:m_i=0\}$. For a wall with $f\le2$ flanks, add $fI$ to its pinched same-wall commutator and subtract its $f$ available occupied-flank projectors, preserving the generating cell-pair label. The resulting $A_X$ vanishes on $P_X$. The remaining scalar from the $2I_j$ is $2-f$, known from the same label. Cross-wall terms that require an excited wall already annihilate $P_X$. The terms added to the commutator cost at most four per wall, and each cell meets two such walls. This gives range three and $\|\{A_X\}\|_0\le a_0=v+8$.

For each term $(T_2)_X$, eliminate its off-diagonal block between $Z_X$ and $P_X-Z_X$ by the same local inverse, now **inside $P_X$** with penalty $\sum_{i\in X}d_i$. Its reduced inverse has norm at most one. Denote the resulting generator by $S_p$, extended by zero to $1-P_X$ termwise. Then $\|S_p\|_0\le w_2$ and $[S_p,H_0]=0$. Conjugation by $\exp(zS_p)$ cancels the endpoint mixing at degree two via $[S_p,\sum_i d_i]$. The remaining $[S_p,\sum_X A_X]$ annihilates the all-$P$ data block of each union of two generating supports on both sides. Each summand of $S_p$ preserves that block and $A_X$ annihilates it. The complete second coefficient is therefore locally block diagonal on $Z_X$, has range at most seven, and has norm at most $w_2(1+16a_0)$. No endpoint mixing has been dropped from the physical spectrum.

## The scalar and the full-space residual bound

For $J\ge3$, the projection of the second coefficient onto all $Z_i$ is a sum of individual pair returns. Indeed $P[S_1,\mathcal D V_1]P=0$ and $P[S_1,(V_1-\mathcal D V_1)/2]P$ equals the negative product of an emission, its reduced resolvent, and a return. Here $P=\prod_iP_i$. In the all-wall-$P$ space the only term emitting from all data is the same-wall $-c_j^\dagger c_j$. With both flanks zero and available, it produces the two orthogonal pairs on the two adjacent cells from the original derivation. Its norm as a creation map $S$ is $\sqrt2$. Every different active wall reaches a different unordered cell pair, including on a three-cell cycle. The resolvent preserves the carrier count of each cell. Thus a cross-wall return has zero projected matrix element. This argument works termwise after labelling each commutator by its generating supports. If a flank is missing, $L^\dagger L$ or $R^\dagger R$ alone is diagonal and the pair is absent. A length-one cell has the left $P$ switch and unit termination and can receive a carrier from either wall. It still has a distinct cell label in either pair.

At $g=0$ each active return is the scalar $-2F(m,l)$ on all the pinned data in its support. Take $F=0$ if $ml=0$. For $g\ne0$ its difference on that subspace has norm at most $g^2/(1-|g|)\le2g^2$. At zero conversion the pair gap is at least 2, and the conversion coefficient has norm at most 2 on two carriers. The single insertion vanishes because it changes the parity of the number of species-$A$ carriers while each source has exactly one such carrier. Summing the higher resolvent insertions gives the stated norm. The scalar argument and the original $F$ formula use the same physical termination. [Scalar resolvent](../d8_wall_band_20261204/SELECTOR.md)

Subtract each scalar $-2F$ times the identity on its generating support. Place the remaining $Z_X$ block in the residual. What remains of degree two consists of operators $B_X$ annihilating $Z_X$ on both sides. Define

$$
 a_1=3a_0,\qquad b_1=7\{w_2(1+16a_0)+4\}.
$$

They bound $\sup_i\sum_{X\ni i}|X|\|A_X\|$ and the corresponding sum for $B_X$. For the scalar subtraction, $2F\le1$ by the two-carrier gap at zero conversion, and each cell meets two generating walls. The allowance four also suffices with the weaker gap $2\Delta$. The retained $Z_X$ residual at degree two has interaction norm at most $4\lambda^2g^2$.

For an explicit bound on the exact transformed Hamiltonian, take $r=8$ and

$$
 \rho=\min\{1,[8r(s_1+w_2+s_2)]^{-1}\},\qquad
 x\le 1/(32r),\quad \lambda\le\rho/2.
$$

An ordered string of $k$ commutators of generators of range at most $r$, starting with an input of range at most $r$, has interaction norm at most $(2r)^k(k+1)!$ times the product of the norms of the input and generators. This follows by using the overlap bound successively and increasing the current support by at most $r$ at each step. For a product of exponentials let $h=\sum_j |z_j|\|G_j\|_0$. Summing the factorials from their Taylor series bounds the dressed input by $(1-2rh)^{-2}$ times its norm. The three cell rotations at $|z|\le\rho$ and the upper rotation at $0\le y\le x$ have $h\le1/(4r)$, giving amplification at most four. The bound covers every ordering of these four rotations and every truncation of their parameters along the integration intervals.

Let $\mathcal U(z)$ be the adjoint action of the three **cell** rotations in the prescribed order. The function $\mathcal U(z)(H_0+zV_1)-H_0$ has interaction norm at most $4(2\rho v+\rho^2 w_2)$ on $|z|=\rho$. To bound the $H_0$ part, telescope the three rotations and integrate their first commutators with $H_0$. These are bounded by $v,w_2,0$, respectively. This avoids inserting $\|H_0\|$ in a tail bound. Cauchy's estimate, applied to the labelled operator-valued series, bounds its tail starting at degree three. Combining it with the integral remainders of the upper rotation, the weak physical perturbation and the residual pinned pair return gives

$$
 \boxed{\displaystyle
  \eta=8(2\rho v+\rho^2w_2)(\lambda/\rho)^3
   +4x\big[16(a+D)+384+5120\lambda/3\big]
   +(4+4M\alpha)\lambda^2g^2.}
$$

At the specified schedule $\eta/\lambda^2\to0$. The full Hamiltonian with wrong-cell weak terms temporarily removed is unitarily equivalent, for $J\ge3$, to

$$
 \mathcal S_{\boldsymbol m} I+K,\quad
 \mathcal S_{\boldsymbol m}=2\lambda N_0+\lambda^2[\nu J-2\sum_j F(m_{j-1},m_j)],
 \quad
 K=\sum_i(h_i+\lambda d_i)+\lambda\sum_X A_X+\lambda^2\sum_X B_X+\sum_X R_X',
 \quad \|R'\|_0\le\eta.                                      \tag{1}
$$

The construction is covariant under relabelling any ordered run of equal cell lengths. Every term of the expanded conjugations retains the union of the cell supports **and edges** of its generating inputs. In particular an interval wrapping a short ring keeps the edge it used. Local inverses depend only on the cells in their own labels. Disjoint commutators vanish and every surviving generating graph is connected. A term surviving deletion of all labels crossing the boundary of a run depends only on that run. This applies to the exact, absolutely convergent tails as well. It would fail if a distant geometry-dependent scalar were silently stored with a one-cell label.

## Repair in an exact ground state

Assume $\lambda\le\Delta$ and $2\lambda(a_1/\Delta+b_1)\le1/2$. Form $K'$ from (1) by dropping any set of seam-crossing interactions, retaining all $h_i+\lambda d_i$. For a ground density matrix of $K'$ define

$$
 y_i=\Delta\langle q_i\rangle+\lambda\langle p_i\rangle,\qquad y=\max_i y_i.
$$

At a chosen $i$, apply the trace-preserving channel that keeps the $Z_i$ diagonal block, dephases its complement against that block, and replaces the complement by a fixed all-zero cell tensor its exterior marginal. In formulas its two contributions are $Z_i\rho Z_i$ and $|0_i\rangle\langle0_i|\otimes\operatorname{Tr}_i[(1-Z_i)\rho(1-Z_i)]$. All exterior expectations are preserved. The onsite energy drops by at least $y_i$. For $X\ni i$, the absolute expectation of $A_X$ before and after repair is at most $\|A_X\|\sum_{j\in X}\langle q_j\rangle$ in each state, using $1-P_X\le\sum_{j\in X}q_j$. Repair sets the selected site's probabilities to zero. The corresponding bound for $B_X$ uses $q_j+p_j$. Each residual costs at most $2\|R_X'\|$ in the difference. The variational principle at a site of largest $y_i$ gives

$$
 y\le 2\lambda(a_1/\Delta+b_1)y+2\eta,\qquad y\le4\eta.      \tag{2}
$$

Every ground state of the full or any cut Hamiltonian obeys this estimate, regardless of degeneracy. In the energy expectation at one seam, apply (2) to $A_X,B_X$ and bound the residual by its local norm. All crossing labels contain a chosen endpoint of that seam. The variational principle applied to full and cut ground states in both directions gives

$$
 |E(K)-E(K_{\rm cut})|\le[1+4\lambda(a_1/\Delta+b_1)]\eta d\le2\eta d          \tag{3}
$$

for $d$ seams. Thus an auxiliary energy of order one can be kept inside every long good run. No inverse energy from its logical spectrum enters. On any component of $k$ cells one also has $|E(K_{\rm component})|\le k\eta$. For the lower bound, summing the estimates $A_X\ge-\|A_X\|\sum_{i\in X}q_i$, $B_X\ge-\|B_X\|\sum_{i\in X}(q_i+p_i)$ pays for both by $\sum_i(h_i+\lambda d_i)$. The upper bound uses a pinned product state. We will use this latter two-sided bound only on replaced cells and for the overall target upper bound.

## Fixed-coupling comparison

Put $b=M+1$, $B=B_M$, $\kappa=5B$, and $W=\sum_{m_i>M}(m_i-M)+\#\{i:m_i<M\}$. The scalar proof gives

$$
 \mathcal S_{\boldsymbol m}-\mathcal S_{\rm target}\ge 2\lambda N_0+B\lambda^2W,
 \qquad \mathcal S_{\rm target}=-\kappa\lambda^2L.
$$

For a missing flank extend $\delta(m,l)$ to $F_\infty$. It obeys the short-cell bound since $F_\infty\ge\delta(M-1,M)\ge b_{M-1}$. It also exceeds $b_m$ for every positive $m$ by applying the original bound at $(m,M)$. The same charging of a target cell's possible $2B$ loss gives at least $B$ per short or zero cell and at least $5B(m-M)-4B\ge B(m-M)$ per long cell. [Length-weighted scalar calculation](GLUING.md)

Let $r_d$ be the number of wrong cells. A wrong ring with $J\ge3$ has $r_d\le W$. Cut every edge incident to a wrong cell, leaving at most $r_d$ good runs and $r_d$ wrong singletons. This uses $d_W\le2r_d$ seams, including the case that all cells are wrong. The physical length of the singletons is divisible by $b$ because both the original total length and every good-cell length are. Replace all wrong singletons by $f=b^{-1}\sum_{m_i\ne M}(m_i+1)\le r_d+W/b$ fresh target singletons, concatenate with the same good runs, and cut between these parts on the resulting target ring. The number of target seams $d_T$ is at most $r_d+f$. As operators on ordered cells, the cut good components agree exactly by the labelled construction above. The singleton bottoms differ from zero by at most $\eta$ each. Since $d_W+d_T\le5W$, $r_d+f\le3W$, and $\sum_{m_i\ne M}m_i\le bW$, (3) gives the physical bottom-energy comparison

$$
 E_{\boldsymbol m}-E_{\rm target}\ge2\lambda N_0+
   [B\lambda^2-13\eta-\beta b\lambda^2g^2]W.                    \tag{4}
$$

It is sufficient to choose $13\eta/\lambda^2+\beta b g^2\le B/2$ for a gap of at least $B\lambda^2W/2$. The target itself satisfies $E_{\rm target}\le-\kappa\lambda^2 L+(\eta/b)L$ by a product trial in the transformed frame.

If $J=1,2$, stop after the two carrier rotations. The local algebra and bounds for $T_1$ hold, even when two sources reach the same cells. The terms $h_i+\lambda T_1$ summed with their actual supports give a nonnegative operator by $h_i\ge\Delta q_i$, $d_i\ge0$, $A_XP_X=0$ and $\lambda a_0\le\Delta$. The full second coefficient has interaction norm at most $w_2$. The upper-rotation and subsequent tails, including retained weak terms, are bounded by $\eta$ per cell. Consequently

$$
 E_{\boldsymbol m}\ge-\lambda^2 J(|\nu|+w_2+\eta/\lambda^2)-\beta\lambda^2 g^2 L.
$$

Here $L\ge3b$ ensures two distinct flanking sites for a single wall. For $J=0$, the bare ring carrier operator is nonnegative by the same row sum argument, and the lower bound is $-\beta\lambda^2g^2L$. Impose also $\eta/\lambda^2\le\min(1,b\kappa/4)$ and $\beta g^2\le\kappa/4$. For $J\le2$ this yields a gap of at least $\kappa\lambda^2L/4$ whenever

$$
 L\ge\max\{3b,8(|\nu|+w_2+1)/\kappa\}.
$$

The inequalities on $t$ and $L$ have independent thresholds. At each fixed admissible $t$ the gap in (4) is uniform in the number of untouched cells. The gap refers to changes of conserved wall pattern.

## Checks and provenance

The `microscopic` researcher (OpenAI Codex, explicitly launched as `gpt-6.2-astra` with `max` reasoning effort) derived this proof. The `boundary` researcher independently checked the unrestricted pair return, the double pin at $m=1$, the missing-flank case and the absence of distinct-wall vacuum returns for three walls. Both the `boundary` researcher and the dedicated `auditor` read the full proof. Their checks included the long-cell commutator norms, the Cauchy bounds, termwise pinching on the three-cell ring, the repair on a mixed marginal and the $13\eta$ comparison. Their challenge about support inheritance led to the explicit prospective-edge convention at a missing flank. The field and exchange are removed on all wrong cells before any rotation. The companion [physical-word checks](boundary_check.py) test small sectors.

Run `python3 micro_check.py` in this directory. With $w=1$, $D=8M$, $u=\chi=1/8$, it verifies all sufficient inequalities by rational arithmetic at $t=2^{-24}$ for $M=4$ and $t=2^{-92}$ for $M=13$. The respective fractions of $B$ spent in (4) are approximately $0.349542$ and $0.223973$. These checks concern wall selection only. The few-wall $L_0$ printed there uses the loose bound $|\nu|\le1+b\kappa$. Each script run for the two examples took under a second locally. The dedicated auditor reran both examples and checked (1)–(4) after the label clarification. No Typhon job was submitted by this worker. [Constant check](micro_check.py)
