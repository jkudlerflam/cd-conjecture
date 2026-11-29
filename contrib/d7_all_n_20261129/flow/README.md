# A single-cut two-pocket schedule at every length

2026-11-29. **[Proved and independently checked.]** For each fixed $n\ge3$, the existing seven-state Hamiltonian has finite physical parameters for which its leading symbol has **exactly four simple Fermi momenta and all ten unordered pair sums distinct modulo $2\pi$**. One isolated band supplies two Fermi pockets. The result gives two nonresonant free modes at arbitrarily large cell lengths. Their number stays at two along this schedule. On compatible finite rings the coordinator proved nonzero-port ground-sector selection under explicit smallness conditions on the physical port and backgrounds, with $\Delta>|g|$. Divergence, thermodynamic interacting matching and a microscopic central charge remain open. [Compatible-ring sector comparison](../../d7_campaign_20261129/NONZERO_PORT.md).

AI researcher `/root/spectral_flow_29`, GPT-6.2 Astra at max reasoning, derived the nodal level, field equations and cut-closing phase response. AI auditor `/root/path_auditor_29` independently reconstructed those arguments, derived the exact second harmonic and completed the ten-pair argument. The researcher checked the auditor's combinatorial valuation and real-control Jacobian. AI researcher `/root/path_resolvent_29` derived the transfer asymptotics and the shifted-moment determinant. The finite check below was written independently of both researchers' transfer code.

## Physical normalization

Use the seven letters `L0,L1,R0,R1,W,A,B`, the original real walks of strength $w$, opposite-sign equal-magnitude ports $\lambda$, conversion $g$, two data fields and independent LL/RR swaps. No physical state or transition support is added. In a fixed $n$-bit cell, the unbiased vacuum clock has $v_j=\sqrt{2/(n+2)}\sin[\pi(j+1)/(n+2)]$, $P_j=v_j^2$, $0\le j\le n$. Write

$$
\gamma_i=\sum_{j>i}P_j,\qquad
\ell_i=\sum_{j\ge i+2}P_j,\qquad r_i=\sum_{j\le i}P_j .
$$

The scalar charged path is $aI-w\,\mathrm{Adj}(P_{n+1})$. The literal excitation field is $\Delta=a-2w\cos[\pi/(n+2)]$. Choose $w=1$ as the energy unit. Define $u=(w/(2a))^2$, $b_a=4u/(2a)^3$ and $W=\lambda^2g^2v_0^4$. The leading symbol in cell momentum $z=e^{ik}$ and units $Wb_a$ is

$$
H(z)=M+z\widehat T+z^{-1}\widehat T^t,\qquad
\widehat T=T/b_a,\qquad M_{ii}=\mu+\eta\gamma_i,\qquad
M_{i,i+1}=\kappa_L\ell_i+\kappa_Rr_i .
$$

Multiply **all four** coefficients $\mu,\eta,\kappa_L,\kappa_R$ by $Wb_a$ on the physical bond. In particular the microscopic L1 and R1 weak fields are $Wb_a(\mu+\eta)$ and $Wb_a\mu$. Hermitian conjugation supplies the lower off-diagonal. Each member uses fixed finite coefficients before the chain-length limit.

Let $R$ be the inverse of the two-path Kronecker sum and $x=R|n,0\rangle$. Active conversion positions run from $0$ to $n-1$, with $U_i=(|i\rangle\langle i|\otimes I)x$, $V_j=(I\otimes|j\rangle\langle j|)x$ and $T_{ij}=-2U_i^tRV_j$. The actual large-mass expansion is

$$
\widehat T_{ij}=-\frac{C_{n-i,j}}4 u^{n-1-i+j}(1+O_n(u)),\qquad
C_{r,s}=\frac{(2r+2s+2)!}{(2r+1)!(2s+1)!}. \tag{1}
$$

The factor after the displayed power is analytic at zero. In the path-transfer heat formula, the endpoint kernel at distance $r$ begins at $(wt)^r/r!$. Its time self-convolution begins at $w^{2r}t^{2r+1}/(2r+1)!$. Integrating the product at distances $n-i,j$ against $e^{-2at}$ gives (1). Bipartiteness adds only even powers of $w/(2a)$, and the finite grid resolvent has a convergent power series beyond some finite mass. In particular $\widehat T_{n-1,0}\to-1$ and $\widehat T_{n-1,1}=-5u+O_n(u^2)$. The index $n-i$ includes the physical one-step offset. [Path-transfer reconstruction](../transfer/README.md).

## Two fields cancel the constant and first harmonics

1. Choose real $\kappa_L=1$, $\kappa_R=-\ell_0/r_0$. The **projected** 0-to-1 link vanishes. All remaining $\beta_i=\ell_i-(\ell_0/r_0)r_i$, $1\le i\le n-2$, are strictly negative because $\ell_i$ decreases and $r_i$ increases. Both microscopic swaps remain nonzero. Their magnitude ratio already grows as $(n+2)^3/(2\pi^2)$ because $\ell_0/r_0=(1-P_0-P_1)/P_0$.
2. Conjugate by $D(z)=\operatorname{diag}(1,z,\ldots,z)$ using $D^* H D$. The dominant intercell link becomes a real seam $-1$ between $n-1$ and 0. At $u=0$ the matrix $H_*$ is a real Jacobi path in the order $1,2,\ldots,n-1,0$ with nonzero links $\beta_1,\ldots,\beta_{n-2},-1$. All its eigenvalues are simple.
3. Let $d_q$ be the Laurent coefficient of $z^q$ in $\det H(z)$. For real parameters $d_{-q}=d_q$ and $d_0(0)=\det H_*$. The term $\widehat T_{n-2,0}$ is constant in the cut gauge. At order $u$ only $\widehat T_{n-1,1}$ contributes to $d_1$. The term $\widehat T_{00}$ starts at $u^{n-1}$ and the first momentum-squared term starts at $u^n$. Put $\tau=\mu+\eta\gamma_0$. Expanding the path cofactor leaves the single unused site 0, giving

   $$
   (d_1/u)(0,\tau,\eta)
   =-5\,\operatorname{adj}(H_*)_{1,n-1}
   =-5(-1)^{n-2}\tau\prod_{i=1}^{n-2}\beta_i . \tag{2}
   $$

4. On sites $1,\ldots,n-2$ let $B$ be the zero-diagonal path with the inherited links and $Q=\operatorname{diag}(\gamma_0-\gamma_i)>0$. Expanding through the seam and site 0 gives

   $$
   d_0(0,0,\eta)=-\det(B-\eta Q). \tag{3}
   $$

   Pick any eigenvalue $\eta_*$ of $Q^{-1/2}BQ^{-1/2}$. Its $n-2$ eigenvalues are simple, including the one-site case at $n=3$. At $\tau=0,\eta=\eta_*$, $H_*$ has a simple zero eigenstate with a node at $n-1$. Equations (2)–(3) make the two-by-two Jacobian of $(d_0,d_1/u)$ in $(\tau,\eta)$ nonsingular. The implicit function theorem gives analytic real $\tau(u),\eta(u)$ killing $d_0,d_1$ at every sufficiently small positive $u$. Use $\mu(u)=\tau(u)-\eta(u)\gamma_0$.

## The surviving harmonic and the four-root count

Work in the ungauged determinant. For a term from a permutation $\sigma$, write $s_i=i-\sigma(i)$. Select its forward $z\widehat T$ rows $F$, backward $z^{-1}\widehat T^t$ rows $N$ and onsite rows $A$. If $q=|F|-|N|\ge2$, equation (1) bounds its power of $u$ from below by

$$
\begin{aligned}
L&=(n-1)q+\sum_{i\in A}s_i+2\sum_{i\in N}(n-1+s_i)\\
 &\ge (n-1)q-|A|=(q-1)n+2|N|.
\end{aligned}\tag{4}
$$

Here $\sum_i s_i=0$, every surviving onsite row has $s_i\ge-1$, and each $n-1+s_i$ is nonnegative. For $q=2$ equality $L=n$ requires no backward rows and every onsite row to use a superdiagonal. The severed first link and the last row both forbid a superdiagonal, forcing forward rows $\{0,n-1\}$ and columns $\{0,1\}$. Therefore the leading second coefficient, up to the real permutation sign, is

$$
d_2=u^n\frac{\prod_{i=1}^{n-2}\beta_i}{16}
\det\!\begin{pmatrix}C_{n,0}&C_{n,1}\\C_{1,0}&C_{1,1}\end{pmatrix}
+O_n(u^{n+1}). \tag{5}
$$

The minor is nonzero because $C_{p,1}/C_{p,0}=(2p+4)(2p+3)/6$ strictly increases with $p$. Every $d_q$ for $q\ge3$ is $O_n(u^{2n})$. Thus on the IFT locus $\det H(e^{ik})/(2d_2)\to\cos(2k)$ in $C^1$ at fixed $n$. Its four simple zeros near $\pm\pi/4,\pm3\pi/4$ exhaust the circle for all sufficiently small $u>0$. Uniform convergence to the simple spectrum of $H_*$ in the cut gauge gives a **single** near-zero band. All other bands stay separated at fixed $n$. In units $Wb_a$, its slopes are of order $u^n$ since $\operatorname{adj}(H_*)$ has finite nonzero trace. There is substantial hierarchy even after normalization by the largest transfer entry.

## Physical controls split all ten pair sums

At an IFT point, label the two positive simple roots $\theta_1,\theta_2$. With real controls their partners are $-\theta_1,-\theta_2$. The uniform field derivative of the determinant tends to $C=\operatorname{tr}\operatorname{adj}(H_*)\ne0$. Varying the **real** part of $\kappa_R$ while fixing $\kappa_L$ changes the formerly cut link by $r_0 z$ in the gauge. All other changed links sit on the positive-index subpath. Thus its determinant derivative converges to $A+B'\cos k$, where $B'=2r_0\operatorname{adj}(H_*)_{1,0}\ne0$ and $A$ is real. The path-end cofactor is, up to sign, the product of all path links.

Evaluating these derivatives at the two positive roots gives a nonsingular two-by-two matrix for sufficiently small $u$, since their cosines tend to different limits. Dividing each row by the corresponding nonzero momentum derivative shows that $(\mu,\operatorname{Re}\kappa_R)$ moves $(\theta_1,\theta_2)$ independently. An arbitrarily small real adjustment avoids the finitely many accidental pair-sum equalities, which are proper lines modulo $2\pi$ in these two angles. Indeed the ten sums of unordered pairs drawn from $\{\pm\theta_1,\pm\theta_2\}$ have distinct coefficient vectors except for the two occurrences of zero.

Finally vary $\kappa_R\mapsto\kappa_R+i\epsilon$. At the limiting real cut matrix its determinant derivative is

$$
\left.\partial_\epsilon\det H(e^{ik})\right|_{u=\epsilon=0}
=-2r_0\operatorname{adj}(H_*)_{1,0}\sin k .\tag{6}
$$

The other imaginary swap changes give zero trace against the real symmetric adjugate at $u=0$. At small $u$ and sufficiently small real displacements this derivative has the same nonzero sign at the two positive roots, by continuity from (6). At reciprocal partners the derivatives of both the determinant with respect to the phase and the determinant with respect to momentum are odd, so $\pm\theta_j$ have identical momentum drift under $\epsilon$. The two positive roots have opposite determinant slopes. The two previously zero pair sums therefore drift with opposite nonzero signs. A sufficiently small nonzero $\epsilon$ splits them and preserves every preceding strict inequality. This proves that all ten products $e^{i(k_j+k_l)}$, $j\le l$, are distinct in an open set of the physical weak-control space for each fixed $n$.

## Independent finite check

The [standard-library verifier](verify_cut.py) directly inverts the literal scalar square grid with exact fractions and verifies its inverse on every row. At $a=8,w=1$ it uses 100-digit decimal arithmetic to solve the two field equations at $n=3,4$. The leading second coefficients are approximately $-2.43\times10^{-6}$ and $-1.50\times10^{-7}$ respectively. The [raw output](small_checks.json) records every harmonic and the field tuples.

A nearby **exact rational** four-flavour example has

$$
\mu=-5.6731194967,\qquad \eta=6.1900305241,\qquad
\kappa_L=1,\qquad \kappa_R=-8+0.0000000046\,i .
$$

All four coefficients are in units $W/262144$. In the degree-eight rational tangent determinant, the Sturm variations at $-\infty,+\infty$ are 6 and 2. The verifier isolates all four simple real roots, checks the point at $k=\pi$, and proves a chord margin greater than $1/1000$ for the ten pair products. This finite certificate is independent of the decimal field solve. Its four Fermi points represent two modes at $n=4$. In the stated complex matrix-unit basis the two weak field magnitudes are $|\mu+\eta|,|\mu|$ and the two swap magnitudes are $|\kappa_L|,|\kappa_R|$, giving a spread of about 15.48. Counting the real and imaginary Hermitian quadratures separately gives a spread of $8/(4.6\times10^{-9})\simeq1.74\times10^9$. The full microscopic bond also contains the large excitation field and the small factors $g,\lambda,Wb_a$. Reproduce the exact finite certificate from the repository root with `python3 contrib/d7_all_n_20261129/flow/verify_cut.py`.

The argument uses the [seven-state microscopic bond](../../unbounded_smaller_d_20261128/compression_rules/README.md) and its [six projected physical controls](../../unbounded_minimality_20261128/restricted/TEAM_A_CONTROLS.md). No express propagation, new readout, biased clock or nine-state theorem enters the schedule.
