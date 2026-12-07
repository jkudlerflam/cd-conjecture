# The first boundary correction on unequal intervals

**[Proved for the quadratic port coefficient.]** Fix the real [eight-state bond](../d8_wall_band_20261204/bond.py) with mass $a=4$, detuning $D\ge1$, walk $0<w\le1/2$, unit express termination, wall chemical potential $\nu\lambda^2$ and physical field $-e\lambda^2g^2$ per occupied datum. Throughout this file the additional data-exchange strength is $\chi=0$. Its no-head return at a wall has an absolutely convergent even series in $g$ at order $\lambda^2$. Relative to the $g=0$ return the entire correction is negative semidefinite and has norm at most

$$
\lambda^2 c(g),\qquad c(g)=\frac{8g^2}{125(1-4g^2/25)},\qquad |g|<5/2.
$$

The bound is independent of both neighbouring interval lengths and holds before fixing the other data endpoints. For the physical schedule $g=t$, $\lambda=t^5$, $U=t^{-30}$, its first term is of order $t^{12}$. The estimates in this file concern the $\lambda^2$ coefficient after eliminating $Q$ and the heads. The [microscopic seam analysis](SEAMS.md) addresses higher port orders and weak physical data exchange.

## The operator on a junction

Index the bulk intervals around a ring by their left walls. Write $m,l$ for the two lengths incident on a junction, with the express source on the $m$ side. At a wall with two bulk flanks the no-head to two-head component of $-C^\dagger C$ on its immediate neighbours is

$$
S=(-|X_A,B\rangle+|X_B,A\rangle)\langle0,0|,\qquad S^\dagger S=2P_{00}.
$$

Both $L,L^\dagger$ and $R,R^\dagger$ annihilate a datum $1$ on their respective flanks. The same-side part on the no-head space subtracts one per zero flank. A missing flank leaves $C=L$, $R$ or $0$, with diagonal $C^\dagger C$ and $S=0$. Thus every length-zero interval adds $2\lambda$ from its two missing flanks. For an interval of length one the two occupied-endpoint penalties count the same site twice. Only its left wall supplies the carrier switch and termination.

A nonzero $S$ places exactly one head in each incident interval. The carrier Hamiltonian $K(g)=K_0+gV$ preserves head count separately on each interval. For $s\ge3$ walls, different junctions have different unordered pairs of interval labels, including on a three-wall ring. Thus their second-order returns have zero cross terms even when two source supports overlap on one physical site. All data outside the two active intervals are spectators. The correction from this junction is

$$
-\lambda^2 S^\dagger K(g)^{-1} S
=\lambda^2\{-2F(m,l)P_{00}+J_{m,l}(g)\}.
$$

At $g=0$ the walks preserve the ordered data left after emission. The prefix parity gauge on the $A,X_A$ walks yields the scalar two-tree matrix in every ordered-word sector. The source orientations have different species on each interval and identical squared return amplitudes. Hence $S^\dagger K_0^{-1}S=2F(m,l)P_{00}$ for all values of the unconsumed endpoints. Put $F=J=0$ for a missing interval.

The one-head zero-conversion operator costs at least $5/2$ by absolute row sums. A low head has outgoing weight at most $2w$ in the interior or $1+w$ at the left endpoint. An express head has weight at most two against diagonal at least $4+D$. The same count applies per head when two heads share an interval. Thus $K_0\ge\Delta=5$ throughout the two-head space. Each head can take at most one conversion move in either direction, so $\|V\|\le2$. For $0<w\le1$ the argument gives $\Delta=2(3-w)$.

Let $R=K_0^{-1}$, $Y=R^{1/2}S$ and $B=R^{1/2}V R^{1/2}$. Species parity $(-1)^{N_A+N_{X_A}}$ commutes with $R$, changes the sign of $V$, and is $-1$ on the image of $S$. Averaging the $g$ and $-g$ resolvents gives

$$
J_{m,l}(g)=-Y^\dagger\big[(I-g^2B^2)^{-1}-I\big]Y,
\qquad -c_\Delta(g) I\le J_{m,l}(g)\le 0,
$$

where $\rho=2|g|/\Delta<1$ and $c_\Delta(g)=(2/\Delta)\rho^2/(1-\rho^2)$. Its order-$g^2$ coefficient and remaining norm satisfy

$$
J^{(2)}=-(VR S)^\dagger R(VR S),\qquad
\|J_{m,l}(g)-g^2J^{(2)}\|\le\frac{2}{\Delta}\frac{\rho^4}{1-\rho^2}.
$$

## The scalar and hopping at order $\lambda^2g^2$

Use the finite terminated trees $h_m,h_l$ and put $R_2=(h_m\otimes I+I\otimes h_l)^{-1}$, $x=R_2|X_{m-1},D_0\rangle$. For $0\le i<m-1$ and $0\le j<l-1$ let

$$
u_i=(\Pi_i\otimes I)x,\qquad v_j=(I\otimes\Pi_j)x,\qquad \Pi_i=|D_i\rangle\langle D_i|.
$$

On the active $00$ subspace, label the $m-1$ unconsumed left bits, followed by the $l-1$ unconsumed right bits, in their physical order. With their Jordan–Wigner annihilators the full coefficient is

$$
J^{(2)}=C^{(2)}I+\sum_{i,j}T_{ij}(c_i^\dagger c_{m-1+j}+c_{m-1+j}^\dagger c_i),
$$

$$
C^{(2)}=-\sum_i u_i^{\mathsf T}R_2u_i-\sum_j v_j^{\mathsf T}R_2v_j,
\qquad T_{ij}=-2u_i^{\mathsf T}R_2v_j.
$$

Indeed, for two insertions on one leg the opposite orientations give $c_i^\dagger c_j$ and $c_i c_j^\dagger$ against the same real symmetric kernel. Their sum contracts to its trace. For one insertion on each leg, the full left parity on the $X_A$ source supplies the intercell string. The relative minus between sources and the two time orderings give the factor $-2$ in $T$. These are the word rules of the [original derivation](../d8_wall_band_20261204/DERIVATION.md) on ordered tapes of unequal lengths. Pinning the outer flanks to zero restricts $T$ to the $i+1,j$ slice for the surviving interior orbitals. $C^{(2)}$ still includes a flip and return on a pinned zero. When $m=1$ or $l=1$ the corresponding sum is empty. When both are one even the full $J(g)$ vanishes because neither head has a datum to convert.

## Uniform comparison in the no-head Hamiltonian through two ports

**[Proved.]** Let $M=n+2\ge2$, $p=M+1$ and choose $\nu,\kappa=5B_M$ and $D$ satisfying the [scalar selector inequality](../d8_wall_band_20261204/SELECTOR.md). Consider rings with $L$ a multiple of $p$ and at least three target cells. Include the full $g$ dependence of the two-port response and retain all no-head endpoint configurations. For $s\ge3$ the resulting operator is

$$
H^{[2]}=2\lambda N_0+\lambda N_{\rm occ,end}
+\lambda^2\left[\nu s+\sum_{\rm walls}\{-2F(m,l)P_{00}+J_{m,l}(g)\}-eg^2 N_{\rm occ}\right].
$$

Here $N_0$ counts length-zero intervals, $N_{\rm occ,end}$ counts occupied flanks with multiplicity, and $N_{\rm occ}$ counts occupied bulk sites. All $\lambda^2$ terms are operators on ordinary spin tensor factors. We compare unrestricted ground energies over the additive data charge.

For a competitor call a cell good when $m=M$ and bad otherwise. Write $N$ for the number of bad cells, $N_<$ for the number shorter than $M$, and $S_+,S_-$ for the sums of $(m-M)_+$ and $(M-m)_+$, respectively. The scalar baseline $\nu s-2\sum F(m,l)$ exceeds the target by at least $B_M(S_++N_<)$. To see this, charge a possible $2B_M$ loss on a good cell preceding a bad one to that bad cell. A long cell with $d=m-M\ge1$ is then worth at least $\kappa d-4B_M\ge B_M d$. A short cell has deficit at least $b_{M-1}$, so it is worth at least $2b_{M-1}-M\kappa-4B_M>B_M$. If either interval is zero then $\delta=F_\infty\ge1/(D+8)\ge b_{M-1}$, since the infinite pair spectral measure has mean $D+8$. This includes all adjacencies in the same bound.

To compare the rest of $H^{[2]}$, write $-2FP_{00}=-2F I+2F(I-P_{00})$. Delete the edges incident on bad cells. Their positive penalties may be dropped for a lower bound and their $J$ terms cost at most $2N c(g)$ in $\lambda^2$ units. The common Hamiltonian on the open good runs retains all their vertex terms. If $e_+\lambda g^2\le1$, where $e_+=\max(e,0)$, an endpoint's pin and field together have a nonnegative coefficient. After dropping the bad cells they can therefore gain at most $e_+g^2 \sum_{\rm bad}d(m)$ in $\lambda^2$ units, where $d(m)=\max(m-2,0)$ counts interiors.

The target ring has room for exactly $R=\sum_{\rm bad}(m+1)/p$ more cells than the number of retained good cells. This is a positive integer for $N>0$. Take a ground state on the retained runs, reset their at most $2N$ seam endpoints to zero by a partial trace and tensoring with $|0\rangle$, and place the runs in the target ring, preserving their orientation. The reset lowers or preserves the endpoint pin plus field and every positive diagonal penalty. Only retained $J$ edges touching a reset cell can rise in energy, by at most $c(g)$ per edge. Each boundary cell has at most one such retained edge. Fill the $R$ spare cells with pinned endpoints and field-minimizing interior bits. All new seam penalties vanish and every new $J$ has nonpositive expectation. This variational construction works for entangled, degenerate and gapless payloads. If the model was already restricted to pinned endpoints the reset is unnecessary.

The excess interior count, with $N_1$ denoting the number of length-one intervals, is

$$
\sum_{\rm bad}d(m)-R d(M)=3(S_+-S_-)/p+2N_0+N_1.
$$

Since $N\le S_++N_<$ and $2N_0+N_1\le2N_<$, the resulting comparison is

$$
E^{[2]}_{\rm wrong}-E^{[2]}_{\rm target}
\ \ge\ 2\lambda N_0+\lambda^2\,[B_M-4c(g)-2e_+g^2]\,(S_++N_<).
$$

On the endpoint-pinned space $4c(g)$ improves to $2c(g)$. Taking the square bracket positive at a fixed nonzero $g$ gives a uniform energy gap between wall-position sectors in $H^{[2]}$. At $g=t$ any fixed finite $M,D,e$ satisfying the scalar inequalities permits this choice. Long wrong intervals keep a cost proportional to their excess length.

For $s=1,2$ on sufficiently long rings the two physical flanks of a wall are distinct. A joint pair source has norm at most $s\sqrt 2$; in the one-wall case the two heads move in the same interval and retain the same per-head row bound. Hence

$$
E^{[2]}_{s}\ge-\lambda^2\left[s|\nu|+\frac{2s^2}{5-2|g|}+e_+g^2L\right].
$$

The target with all data zero has variational energy at most $-\lambda^2\kappa L$. The target wins for $e_+g^2<\kappa$ and $L>(2|\nu|+8/(5-2|g|))/(\kappa-e_+g^2)$. For $s=0$ the energy $-\lambda^2 e_+ g^2 L$ is also the exact microscopic energy for $|g|<2$. All data can take their preferred field value, and the absolute row sum of hops and conversions associated to each carrier is at most $2+|g|$ against diagonal energy at least four. The sectors with one and two walls still require the higher-port comparison for claims at fixed physical couplings.

## Physical-word checks

Run `python3 boundary_check.py --output boundary_checks.json` in this directory with NumPy. The [script](boundary_check.py) uses the literal repeated $64\times64$ bond, including its termination, to construct the one- and two-head matrices. It tests unrestricted return amplitudes, the fermion signs and scalar trace, the even-in-$g$ identity, and both uniform remainder bounds at $a=4$, $D=1$, $w=1/2$, $g=1/3$. The controls test the junction mechanism. Each number in the [output](boundary_checks.json) comes from double-precision arithmetic.

- On lengths $(3,4)$ and $(4,3)$ the respective maximum pinned hopping magnitudes at order $g^2$ are $1.90861\times10^{-10}$ and $3.31838\times10^{-12}$. The corresponding same-side scalars are $-0.00155236$ and $-0.00155292$.
- The $(1,1)$ junction is independent of $g$. Lengths $(1,3)$ and $(2,1)$ both have a nonzero same-side return and zero pinned hopping.
- Literal cyclic two-head matrices for intervals $(1,1,1)$ and $(0,1,2)$ give zero return between different walls. The $(1,2)$ two-wall ring gives a cross-wall entry of magnitude $0.000680362$. The one-wall ring with three bulk sites checks the joint gap bound with both heads moving in one interval.

The GPT-6.2 Astra Max boundary researcher derived the junction bound and the reset comparison, ran these checks locally, and exchanged the endpoint and three-wall calculations with the independent auditor and microscopic researcher. NumPy 2.3.5 and 2.5.5 produced byte-identical JSON. The second local run took 0.22 seconds. No Typhon jobs were used for these checks.

## Independent check of the sharpened scalar estimate

For $0<w\le1$ I separately verified the [linear scalar detuning bound](../small_d_campaign_20261207/SCALAR_COST.md). Here are the inequalities that determine its constants. At each right spectral value $E$ the left deficit is at least $c_w/(D+5+E)^{2m}$, where $c_w=1-1/(4-2w)$. The initial product of the infinite and finite endpoint Green functions is at least $(D+5+E)^{-2}$. Each successive step contributes at least $(D+4+E)^{-2}$, and the right datum endpoint has spectral mean four. Convexity gives $c_w/(D+9)^{2m}$ after averaging. For the right replacement, the ordinary-arm tail changes its self-energy by at most $w^{2l}/(D+5)^{2l-1}$ and the terminated express-arm contribution by at most $1/(2D+5)^{2l+1}$. The product of the two root Green functions is at most $(D+3)^{-2}$. Multiplying the resulting deficit by $(D+4)^{2l}$ gives at most $[D+4+1/(2D+5)]/(D+3)^2<1$. The corresponding left upper bound is $2/(D+4)^{2m}$.

Consequently $B_M=3/(D+4)^{2M}$ is valid. At $D=8M$, the ratio $2b_{M-1}/B_M$ exceeds $(8M+4)^2/12>5(M+1)$, since $c_w\ge1/2$ and $\exp[-10(M-1)/(8M+4)]>1/4$. This check covers the scalar inequality alone. Using this $D$ to count simple Fermi points requires the separate band hypotheses.
