# Selecting the three-marker run and the data spacing at scalar order

December 7, 2026. **[Proved at the two leading scalar orders on compatible finite rings.]** The target is $WWW$ followed by $M=n\ge1$ binary data sites. This proof uses the trimer port $WW\leftrightarrow X_A B-X_B A$, ordinary crossings $sW\leftrightarrow Ws$ of strength $h$, and penalty $U$ for a head-head bond or ordinary $sW$. Take $a=4$, $0<w\le1/2$, add a unit potential on $WX_A,WX_B$, and put $\alpha=(\lambda h/(2U))^2$. All small-parameter comparisons below take place at fixed ring length. The local controls depend on $M$.

## Two scalar coefficients and their geometry

In the all-data/marker space give each $W$ the compensating energy $+\lambda^2/U$. Each physical source puts two adjacent heads at the used bond. Its penalty count is two if there is a $W$ just to its right, one otherwise. The two source components are orthogonal. In a run of length $k\ge2$ this gives total scalar lowering $-(\lambda^2/U)[2+(k-2)]=-k\lambda^2/U$. An all-$W$ ring has one source per bond with penalty two and the same compensation. A singleton costs $+\lambda^2/U$ net. Distinct two-head source words have a unique adjacent ordered pair identifying the emitted bond on the stipulated sufficiently long rings, so this coefficient is diagonal. The minimizing space contains all patterns without singleton markers, including the wall-free and all-wall configurations.

The leading source at scale $\alpha$ comes only from $X_s t W\to X_s W t$ with precisely one trailing $W$ in the run after the emission. Its energy denominator is $2U$. The two species orientations retain their relative minus sign. With no penalty, each $W$ is fixed and each open interval has a conserved head count. When the intermediate mask has at least three markers, the two populated intervals share a unique intervening marker. Reversing the leading source must fill both immediately adjacent sites with $W$ and restores the same neutral mask. This also holds if some other intervals have length zero. At $g=0$ the data retain their order and source gauge phases cancel on return. Thus the coefficient at $\alpha g^0$ is diagonal and constant over the payloads for each such mask. [Literal mask and code checks](trimer_checks.json)

For an active interval with $m$ data define $h_m$ by express positions $0,\ldots,m$ of energy $a+D$, low positions $0,\ldots,m-1$ of energy $a$, ordinary/express hoppings $-w,-1$ and the switch of amplitude $-1$ at position zero. Its express position zero has the extra unit potential. At $m=0$ only that express position exists. The low position $m$ is absent because ordinary heads cannot precede $W$ in zero penalty. Define, for $m\ge0,l\ge1$,

$$
F(m,l)=\langle X_m,D_0|(h_m\otimes I+I\otimes h_l)^{-1}|X_m,D_0\rangle .
$$

Consider a mixed ring with marker runs $k_j\ge2$, separated by $m_j\ge1$ data immediately after run $j$. At a run of length two there is no leading source. At $k_j=3$ its scalar energy in units of $\alpha$ is $-2F(m_{j-1},m_j)$. At $k_j\ge4$ the entering express head is squeezed into $W X_s W$ where the ordinary head is forbidden. Its scalar contribution is $-2F(0,m_j)$. The right low path exists for every $m_j\ge1$.

## Boundary bounds

Use $F_\infty$ with a semi-infinite pure left express path, viewed at its tip, and the two joined semi-infinite arms on the right from $D_0$, retaining the unit termination at $X_0$ on the right. Set $\delta=F_\infty-F$. The boundary recursion of the [eight-state selector](../../d8_wall_band_20261204/SELECTOR.md) gives, with the actual unequal truncation lengths,

$$
\delta(m,l)\ge b_m=\frac{2}{3(2D+2a+4)^{2(m+1)}},\qquad
\delta(M,M)\le B=\frac{2}{D^{2(M+1)}}+\frac{4^M}{D^{2M+1}} .
$$

Indeed split the comparison by replacing the left arm first. For a spectral value $y$ of $h_l$ let $b=D+a+y$, $r=1/(b-r)$ the small positive root. The finite left Green function is $f_b^m(x)$, $f_b(z)=1/(b-z)$, $x=1/(b+1-\eta_m)$, where $\eta_m$ is the end Green function of the $m$-site low path at shift $y$, with $\eta_0=0$. Row sums give $1\le y\le a+D+3$, $0\le\eta_m\le 1/3$. The difference $r-x=(1-\eta_m+r)rx$ is at least $2/[3(b+1)^2]$ and at most $2r^2$. Each iterate multiplies the difference by $r f_b(z)$, between $b^{-2}$ and $r^2$ at the iterates starting at $x$ (here $f_b(z)\ge b^{-1}$). Thus the left deficit is at least $b_m$ and at most $2D^{-2(m+1)}$ after averaging the right spectral measure.

For the right replacement the left spectral parameter is at least $D+a-2$. The finite right tree is a principal truncation of the infinite one. The first omitted low position is $l$ steps from the source, and any omitted express position is still farther. The nonnegative resolvent walk expansion bounds the right deficit by $(D+6)^{-1}\sum_{r\ge2l}[2/(D+6)]^r\le 4^l/D^{2l+1}$. In particular $b_{M-1}$ has order $D^{-2M}$ whereas $B$ has order $D^{-2M-1}$.

## Diagonal controls

Take rational $D$ large enough for the desired band inequalities and

$$
2b_{M-1}>(5M+10)B,\qquad 2F(M,M)>(5M+10)B .
$$

The second condition follows for large $D$ from the diagonal inverse bound $F(M,M)\ge1/(2a+D)$. Put $\kappa=5B$, $\mu=\kappa$ and $\sigma=2F(M,M)-\kappa(M+3)$. Add the neutral diagonal

$$
\alpha\,[\mu N_W+(\sigma-3\mu)N_{\rm runs}].
$$

The physical bond projectors $W0,W1$ count these runs in the headless mixed ring. Their extension away from the vacuum affects higher port orders. On a uniform target the reference energy is $-\kappa$ per physical site in units of $\alpha$.

Assign each run its preceding data gap. For $k_j\ge3$ its excess over reference is

$$
(\mu+\kappa)(k_j-3)+\kappa(m_{j-1}-M)
        +2[\delta(l_j,m_j)-\delta(M,M)],
\qquad
l_j=m_{j-1}\ (k_j=3),\quad l_j=0\ (k_j\ge4).
$$

For $k_j=2$ replace the last difference by $2F(M,M)$. A target cell followed by a target costs zero. Any loss from a target followed by a defect is at most $2B$ and can be charged once to that defect. For $k_j=3$, a long gap then costs at least $\kappa-4B>0$, and a short one costs at least $2b_{M-1}-M\kappa-4B>0$. For $k_j\ge4$ use $b_0\ge b_{M-1}$ in the latter inequality. For $k_j=2$ the cost is at least $2F(M,M)-(M+1)\kappa-2B>0$, using $m_{j-1}\ge1$. Thus every defect loses. The all-$W$ and no-$W$ rings have respective costs $\mu L$ and zero before subtracting the negative reference.

If the neutral ring has at most four markers, its active zero-penalty mask can have fewer than three. Interfering returns may then mix masks. At most four adjacent-pair sources act on a basis vector. Conversely an active low word has only two heads, so at most two oriented ways to reconstruct an input by filling its two head positions across their intervening $W$. This gives a length-independent operator norm bound on the source by the row and column sums. The two-head Green function has length-independent norm since its diagonal gap exceeds its walk/switch row sum per head at the stated couplings (ordinary cost $4$, express cost at least $5$). The two diagonal controls have bounded norm on these few-marker masks. Their lowest $\alpha$ energy is therefore bounded below independently of $L$ and loses to the target for sufficiently long compatible rings. The leading sources preserve the total number of markers on return, so these exceptional masks cannot mix with the large-marker block at this order.

The coefficient comparison is strict for each fixed compatible finite ring, with a gap to non-target masks before the band scale $\alpha g^2$. At finite $U,h,\lambda$ wall masks need not be conserved. The conclusion concerns the limiting low band and finite-ring perturbation theory. A thermodynamic selection theorem at fixed microscopic coefficients or a statement of exact finite-coupling support in the target mask would require further bounds.
