# One physical imaginary exchange separates the seven-state trimer Fermi points

**[Proved for the selected leading band, independently checked.]** For each integer $n\ge 1$ the physical trimer has finite carrier parameters and a single imaginary data exchange such that all $2n$ leading Fermi points are simple and all $n(2n+1)$ unordered momentum-pair sums, including doubles, are distinct modulo $2\pi$. The same parameters satisfy the scalar spacing inequalities for $WWW$ followed by $n$ data sites. The ratio of exchange to field can be fixed to $\pi/3$ for every $n$. Exact finite members at $2\le n\le8$ also work at ratio one. The band, energy scales, and physical units are given below. The theorem concerns the finite-ring perturbative coefficients, with the cell Bloch symbol evaluated over its whole Brillouin zone.

## Physical bond and projection

Use the seven physical letters and the 15 reversible transitions of the trimer. Write $\epsilon=\tau g^2=t^{30}/4$ for $g=t$, $h=t^{-3}$, $U=t^{-12}$, $\lambda=t^5$ and $\tau=(\lambda h/(2U))^2=t^{28}/4$. Keep the physical data-one energy $-\epsilon e$, $e>0$. Add to each repeated nearest-neighbour bond

$$
i\epsilon\chi\bigl(|10\rangle\langle01|-|01\rangle\langle10|\bigr).
$$

This adds one reversible support, two directed matrix units, and one real coefficient if varied independently. Fixing $\chi/e$ ties it to the existing field. The resulting count is 16 reversible supports on seven actual states. The norm of the added bond is $\epsilon|\chi|$. It preserves both microscopic charges. At a selected mask, all bonds inside a marker run, both run interfaces, and every bond incident to a marker give zero. Interior data bonds realize the adjacent fermion current with Jordan–Wigner signs cancelling. Projection on arbitrary configurations of the data bits therefore gives exactly $i\epsilon\chi J$, with $J_{i,i+1}=1$, $J_{i+1,i}=-1$ and every other entry zero. At $n=1$ there is no intracell data bond. Inserting this weak exchange into a carrier propagator brings additional powers of the source on a fixed ring. The order-$\tau$ scalar comparison is unaffected. In the conventions of the original real transfer $T$ and cell momentum $k$, the symbol in $\epsilon$ units is

$$
H(k)=zT+z^{-1}T^{\mathsf T}-eI+i\chi J,\qquad z=e^{ik}.
$$

For $\chi=0$, $H(-k)=\overline{H(k)}$. Each opposite pair has sum zero, permitting transfer between different such pairs for $n\ge2$. Translation and charge conservation alone allow these quartics. Their microscopic coefficients and their renormalization flow require separate calculations. [Physical trimer and its two-carrier reduction](../d7_wall_compression_20261207/TRIMER.md)

## The finite express arm supplies the missing asymmetry

Fix $a=4$ and write $m=n+1$, the length of the express arm. Denote its matrix by $C_X=DI+C_0$, where $C_0$ has diagonal $a+1,a,\ldots,a$ and off-diagonals $-1$. The ordinary arm has length $n$ and hopping $-w$. The switch joins $D_0$ and $X_0$ with amplitude $-1$. Use $\zeta=i\omega$ for the Laplace variable and set

$$
q_D(\zeta)=\frac1{\zeta+a-[(\zeta+C_X)^{-1}]_{00}},\qquad
L_D(\zeta)=\frac{D^{2m}}{\det(\zeta+C_X)^2}.
$$

The endpoint cofactor gives $[(\zeta+H_n)^{-1}]_{X_n,D_i}=[(\zeta+H_n)^{-1}]_{D_0,D_i}/\det(\zeta+C_X)$. The pair endpoint Green function is the time integral of the product of the two one-head returns. Differentiating it once in a potential on ordinary orbital $i$ of the left rail and once in a potential on $j$ of the right gives $-T_{ij}=2u_i^{\mathsf T}Rv_j$ in the notation of the trimer. Each differentiated one-head return has Laplace transform minus the square of its endpoint-to-readout resolvent. The two minus signs cancel. Thus $-D^{2m}T$ is the real time inner product of the left and right return convolutions, with the left transform alone multiplied by $L_D$.

Take $w\to0$ **at fixed finite $D$**. Put $s=w^2$, $E_{ii}=s^i$ for $0\le i<n$. The shortest path from $D_0$ to $D_i$ gives

$$
[(\zeta+H_n)^{-1}]_{D_0,D_i}
=w^i q_D(\zeta)(\zeta+a)^{-i}+O_{n,D}(w^{i+2}).
$$

At zero ordinary hopping only $D_0$ is dressed by the switch. Backtracking on the ordinary arm costs two additional hops. The convergent ordinary-hop Neumann expansion at small $w$ is uniform on the imaginary axis by the gap. Equivalently the finite pair inverse is rational in $w$ and conjugation by alternating ordinary-site signs gives the even powers after extracting $w^i$ on a single pass. It follows that

$$
A=-D^{2m}T=E C(s,D) E,\quad C(s,D)=M_D+O_{n,D}(s),
\qquad
(M_D)_{ij}=\langle L_D F_i^D,F_j^D\rangle,
\quad F_i^D(\zeta)=q_D(\zeta)^2(\zeta+a)^{-2i}.
$$

Here $\langle u,v\rangle=(2\pi)^{-1}\int\overline{u(i\omega)}v(i\omega)\,d\omega$. For rational $D$, the entries of $M_D$ are rational as coefficients of the rational pair-graph formula for $T$. The limit $D\to\infty$ gives the symmetric positive Gram of

$$
f_i(x)=\frac{x^{2i+1}e^{-ax}}{(2i+1)!},\qquad x\ge0 .
$$

At infinite $D$ this Gram would keep the symbol even in $k$ for every intracell current. We need the first correction on the actual finite arms.

Write $c_l$ for the $m$ eigenvalues of $C_0$. All lie in $[a-2,a+3]$. Each factor $D/(D+c_l+i\omega)$ in $L_D$ has modulus at most one. Telescoping the $2m$ factors gives the uniform majorant $D|L_D-1|\le2\sum_l|c_l+i\omega|$ and the pointwise limit

$$
D(L_D-1)\longrightarrow -2m\zeta-2\operatorname{tr} C_0.
$$

On the imaginary axis $q_D$ is the diagonal resolvent of the zero-walk rail and has a uniform $O((1+|\omega|)^{-1})$ bound. Therefore dominated convergence applies to the product of the two $F_i^D$ and this majorant. Let $N_D$ be their symmetric Gram before multiplication by $L_D$. Then $D(M_D-N_D)$ tends entrywise to $\langle -2m f_i'-2\operatorname{tr}(C_0)f_i,f_j\rangle_{L^2(0,\infty)}$. There is no boundary term since $f_i(0)=0$.

For $1\le r<n$, let $I=(0,\ldots,r-1)$ and let $I'$ replace $r-1$ by $r$. Write $A_I(\mathbf x)=\det[f_i(x_l)]_{i\in I,1\le l\le r}$ and $c_r=(2r-1)!/(2r+1)!$. The Vandermonde determinant in $x_l^2$ gives $A_{I'}=c_r A_I\sum_l x_l^2$. The two transposed minors of $N_D$ are equal for every $D$. To differentiate their difference for $M_D$, replace one left factor by its first correction in each summand of the determinant. By the determinant integral (Andréief's identity), replacing one row by its time derivative and summing over rows acts as $\partial=\sum_l\partial_{x_l}$ on $A_I$. The common real scalar correction cancels, giving

$$
\begin{aligned}
\lim_{D\to\infty}D\left(\det (M_D)_{I,I'}-\det(M_D)_{I',I}\right)
&=\frac{-2m}{r!}\int_{\mathbb R_+^r}
 [(\partial A_I)A_{I'}-(\partial A_{I'})A_I]\,d^r x\\
&=\frac{4m c_r}{r!}\int_{\mathbb R_+^r} A_I(\mathbf x)^2\sum_l x_l\,d^r x>0.
\end{aligned}
$$

The terminal delay splits every required almost-principal minor at order $1/D$. For all sufficiently large finite integer $D$, all these imbalances are positive, all leading principal minors of $M_D$ are positive, and $M_D+M_D^{\mathsf T}$ is positive definite. The last two conclusions follow from convergence to the Gram of the linearly independent $f_i$. Choose such a $D$ also above the real trimer's scalar threshold, which is uniform for $0<w\le1/2$ at fixed $n$.

## All unordered products and all $n$ crossings

For clarity, multiply the symbol by $-D^{2m}$, put $u=D^{2m}e$, $b=-i\chi/e$, and $B=I+bJ$. The polynomial of possible Fermi phases is

$$
P(z,u)=\det(z^2 A+zu B+A^{\mathsf T}).
$$

The hierarchical discriminant proof for a real transfer $E C(s)E$ uses only nonzero leading principal minors and nonzero differences of the almost-principal minors above. Its algebra is recalled here to specify its application to the finite seven-state graph. Put $F_0=F_1=1$, $F_l=F_{l-1}+b^2 F_{l-2}$, $R_l=F_{l-1}/F_l$. Write $M_r(s)=\det C(s,D)_{I_r,I_r}$, $I_r=(0,\ldots,r-1)$ and $M_0=1$. Define

$$
\delta_r=\frac{\det (M_D)_{I_r,I'_r}-\det(M_D)_{I'_r,I_r}}{M_r(0)},\qquad
h_r=b\,\delta_r R_{n-r},\qquad h_0=h_n=0.
$$

For generic $b$, the eigenvalues $\alpha_j(b)$ of $B^{-1}A$ for $0\le j<n$ satisfy

$$
\alpha_j(b)=s^{2j}\frac{M_{j+1}(s)}{M_j(s)}R_{n-j}(b)
\big[1+s(h_{j+1}-h_j)+O(s^2)\big].
$$

Indeed in the $r$th elementary symmetric coefficient of $B^{-1}A$, Cauchy–Binet picks the principal set $I_r$ at order $s^{r(r-1)}$. Replacing one of the two sets by $I'_r$ gives its only relative order-$s$ terms. The corresponding inverse minors of $B$ are $\mp b F_{n-r-1}/F_n$ and the principal one is $F_{n-r}/F_n$. The characteristic polynomial then has one nonzero simple root at each scale $s^{2j}$ by its two leading terms. The product of the $r$ largest eigenvalues contributes the elementary coefficient up to relative $O(s^2)$, giving the displayed quotient. [Full hierarchical expansion and product-discriminant proof](../d8_arbitrary_chirality_20261207/analytic.md)

At large $u$, the large and small roots are asymptotic to $-u/\alpha_j(b)$ and $-\alpha_j(-b)/u$, respectively. Products of two large, one large and one small, or two small roots have different powers of $u$. Within the pure groups, or between distinct indices in a mixed product, the leading phase factors involve the respective products or ratios of $R_{n-j}$. For $l\ge2$ the first positive $|\operatorname{Im}b|$ pole of $R_l$ is $[2\cos(\pi/(l+1))]^{-1}$. At this pole all shorter $R$'s are finite and nonzero. Thus $R_2,\ldots,R_n$ are multiplicatively independent modulo constants and $R_1,\ldots,R_n$ are linearly independent. These facts separate distinct unordered pure products and off-diagonal mixed products. The remaining diagonal mixed products have expansion $\alpha_j(-b)/\alpha_j(b)=1-2s(h_{j+1}-h_j)+O(s^2)$. Every $\delta_r$ is nonzero, so $h_1,\ldots,h_{n-1}$ are linearly independent and their successive differences with zero endpoints are distinct. At $n=1$ there is only one such product. Exceptional positive slopes lie in the zero or pole sets of finitely many nonzero rational functions with algebraic coefficients at this fixed integer $D$. Therefore $\chi/e=\pi/3$ avoids all exceptions. A rational slope arbitrarily close to one can alternatively be chosen for each $n$.

Choose $w>0$ sufficiently small that the strict product comparisons hold, $w\le1/2$, and $C(s,D)+C(s,D)^{\mathsf T}>0$. For these same parameters the large-$u$ test ensures the discriminant of the polynomial of all unordered products of the $2n$ roots, including squares, is nonzero for some $u$. Indeed this polynomial is the characteristic polynomial of the symmetric square of the companion matrix of $P/\det A$. The discriminant is polynomial in $u$ because $\det A\ne0$ is fixed. Outside finitely many $u$ all $n(2n+1)$ products are distinct. In particular the $2n$ roots themselves are simple.

Congruence by $E$ gives $A+A^{\mathsf T}>0$. For all sufficiently small positive $u$, the Hermitian symbols at $k=0$ and $k=\pi$ have opposite definite signs. Each half-circle must then contain at least $n$ crossings, counted with multiplicity. Choose $u$ in this open interval avoiding the finitely many exceptional values. The phase polynomial has degree $2n$ and nonzero constant term, so exactly $n$ crossings occur on each half and all are simple. A simple determinant root has a one-dimensional kernel and nonzero group velocity. Hermiticity, the strict endpoint signs, the simple crossing slopes and the nonzero product gaps give an open neighborhood of each such example. The choice of $D,w,u$, the neighborhood and the gaps can depend on $n$.

## Scalar selection at the finite certificate controls

The following refinement of the trimer bounds permits smaller express energies in the finite examples. Use the notation $F(m,l)$ of the selector for the two-head diagonal return at a triple run with data gaps $m,l$, and $F_n=F(n,n)$. Write $d_*=D+2a-2$. For $0<w\le1/2$ a lower bound for the loss relative to the infinite arms at a short preceding gap $m$ and an upper bound for the loss at the target $(n,n)$ are

$$
\bar b_m=\frac{2}{3(D+2a+1)^{2m+2}},\qquad
\bar B_n=2D^{-2n-2}
 +\frac{(4w^2)^n d_*^{-2n-1}+4^{n+2}d_*^{-2n-5}}{1-4/d_*^2}.
$$

For the replacement of the left arm by the half-line, the original lower bound before right spectral averaging is $2/[3(D+a+E+1)^{2m+2}]$. The right $D_0$ spectral measure has total mass one and mean $a$, for every $l\ge1$. Jensen gives $\bar b_m$. The original upper bound on this left replacement at $m=n$ is $2D^{-2n-2}$. For the right replacement, the left half-line is now purely express, hence $E\ge D+a-2$ and all right-path walk denominators are at least $d_*$. An omitted closed walk from $D_0$ either reaches the first missing ordinary site $D_n$ or the first missing express site $X_{n+1}$. The former requires $n$ ordinary edges on the way out and the same $n$ on return, and contributes at most $w^{2n}$ in hopping weights. The latter requires at least $2(n+2)$ edges. The graph is a path with at most $2^k$ walks of length $k$, all closed lengths even, and every other edge weight at most one. Summing the two geometric tails gives the stated upper bound. Double counting a walk can only raise this bound. [Original scalar deficit and run assignment](../d7_wall_compression_20261207/wall_device/SELECTOR_AUDIT.md)

Set $\kappa=5\bar B_n$, $\nu=[2F_n-(n+3)\kappa]/3$, $\rho=\nu+\kappa$. With $F_n$ computed by the same exact rational pair solve as $T$, the seven examples below have $\nu>0$ and

$$
\min\big\{\kappa-4\bar B_n,\;2\bar b_{n-1}-n\kappa-4\bar B_n,\;
\rho-n\kappa-4\bar B_n,\;2F_n-\rho-n\kappa-2\bar B_n\big\}>0.
$$

This is a scalar per-defect bound in $\tau$ units on the runs covered by the original defect assignment, after charging the adjacent target cell's worst possible loss. Singletons pay at the earlier order $\lambda^2/U$. The original scalar comparison treats the all-data, all-marker and small-marker-count sectors separately. These statements concern the indicated coefficients.

## Seven finite members, at the same band and selector controls

Use $a=4$, $w=1/2$, $D=8(n+1)$, unit termination, and **equal physical coefficients** $e=\chi=10^{-q}$ in $\epsilon=\tau g^2$ units. The table gives rigorous lower bounds rounded downward. The momentum chord is the distance between the phases $\exp[i(k_a+k_b)]$ for two different unordered pairs, with $a=b$ included. Velocity uses the cell momentum, so the velocity in physical site spacings is $(n+3)$ times the tabulated cell velocity. At the same $e$, each real seed $\chi=0$ has $2n$ simple crossings and $n$ pairs with sum zero.

| $n$ | $D$ | $q$ | right + left | distinct sums | minimum chord $>$ | minimum $\vert\partial_k E\vert/\epsilon$ $>$ | scalar excess per defect in $\tau$ units $>$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 24 | 15 | 2 + 2 | 10 | $2.1027\,10^{-2}$ | $4.1408\,10^{-16}$ | $5.1814\,10^{-8}$ |
| 3 | 32 | 23 | 3 + 3 | 21 | $9.1287\,10^{-4}$ | $1.9801\,10^{-23}$ | $1.0587\,10^{-11}$ |
| 4 | 40 | 31 | 4 + 4 | 36 | $6.4964\,10^{-4}$ | $2.0363\,10^{-31}$ | $1.2781\,10^{-15}$ |
| 5 | 48 | 40 | 5 + 5 | 55 | $2.3036\,10^{-4}$ | $4.7234\,10^{-39}$ | $1.0149\,10^{-19}$ |
| 6 | 56 | 48 | 6 + 6 | 78 | $8.8439\,10^{-6}$ | $2.1782\,10^{-47}$ | $5.6971\,10^{-24}$ |
| 7 | 64 | 57 | 7 + 7 | 105 | $1.2174\,10^{-5}$ | $1.0035\,10^{-55}$ | $2.3835\,10^{-28}$ |
| 8 | 72 | 66 | 8 + 8 | 136 | $6.7210\,10^{-6}$ | $8.0304\,10^{-65}$ | $7.7673\,10^{-33}$ |

The scale of the weak terms matters. At $n=8$, $|T_{00}|\simeq4.2437793\,10^{-37}$ and $\min|\partial_k E|/(\epsilon|T_{00}|)>1.89227\,10^{-28}$. The signed intervals in the certificate also resolve unequal velocities *within* a chirality. A higher field can remove a pair. For example, keeping $n=5,D=48$ and increasing both weak controls to $10^{-39}$ gives only eight simple crossings. The $n=5$ row uses $10^{-40}$.

At these fixed rail and scalar controls, both $e$ and $\chi$ can vary independently. The certified relative radii for $n=2,3,\ldots,8$ respectively are $10^{-4},10^{-5},10^{-5},10^{-4},10^{-6},10^{-5},10^{-5}$. Throughout each such rectangle there remain $2n$ simple crossings and the pair chord exceeds half its central lower bound. At $n=8$ this gives a chord above $3.3605\,10^{-6}$ throughout the rectangle. To verify it, let $c$ be the central chord lower bound and bracket each central crossing in cell momentum with half-width $h=c/8$ (rounded down). These intervals are disjoint since multiplying any two Fermi phases by a common Fermi phase shows their chord is at least $c$. Hermiticity bounds the spectral norm of the inverse at each bracket end by its maximum absolute row sum. Arb bounds all these row sums, and the code selects a relative radius $\eta$ for which every bound times $3\eta e$ is less than one in the same energy units. Indeed $\Vert iJ\Vert\le2$, so the two perturbations together have norm at most $3\eta e$. Each bracket therefore retains its determinant sign change. The degree $2n$ forces exactly one simple root in each. Moving any four momenta by at most $h$ changes the distance between their two products by at most $4h$.

The rational rail solve uses two copies of the seven-state trimer's $(2n+1)$-site tree, a source at $(X_n,D_0)$, a $+1$ at $X_0$, and the two **aligned** ordinary coordinates $(D_i,D_j)$. The shared interval routines receive only the resulting matrix and the two weak strengths. They construct the Cayley determinant of the full finite symbol, enclose one simple zero per disjoint disk by Rouché's theorem, and check all products using outward-rounded angular differences on the circle. An adjugate/kernel calculation bounds the signed velocity at each root. The script also compares the projected imaginary bond to the fermionic current on every data occupation in each cell and tests the selector inequalities exactly. Reproduce the JSON from the repository root with Python, python-flint 0.9.0 and SymPy. The full default check takes about one second locally. [Certificate code](chiral_certify.py) · [Momentum and velocity intervals](chiral_checks.json)

```bash
python3 contrib/d7_fixed_coupling_20261207/chiral_certify.py --output /tmp/chiral_checks.json
cmp /tmp/chiral_checks.json contrib/d7_fixed_coupling_20261207/chiral_checks.json
```

The chiral derivation, finite certificates and scalar refinement were developed with GPT-6.2 Astra at maximum reasoning. A separately assigned GPT-6.2 Astra auditor independently derived the finite-arm correction, its almost-principal-minor sign and the scalar estimates. The auditor reconstructed the transfer via a rational Sylvester solve on a differently indexed path. Comparison to the direct pair solve gave exact equality for all 203 entries over the seven sizes. At $n=2,8$ the auditor proved opposite definite endpoint inertias by rational elimination and tested the symmetric-square characteristic polynomial over the prime field of order 998244353. Its derivative gcd had degree 0 for the imaginary exchange and degrees 1 and 7 for the respective real seeds. [Independent audit code](audit_chiral.py)

## Infrared scope

Charge conservation and the strict pair-sum condition exclude momentum-conserving number-preserving quartic transfer between different unordered pairs of these leading points. Forward scattering is still allowed. The real Hamiltonian permits pair transfer by its reciprocal momenta. Neither its flow nor a fixed-coupling many-body flow for the modified physical model follows from the determinant. A volume-uniform matching to the interacting payload, and control of its thermodynamic wall state, are separate inputs. At each fixed $n$ a finite leading gap in pair sums permits small changes of the Fermi points. The scale small enough for a microscopic derivation can depend strongly on $n$, as can the smallest velocity.

Linearizing the free symbol gives $n$ right-moving and $n$ left-moving complex fermion branches with nonzero speeds. The free interval-entropy logarithmic coefficient is $n/3$. This mode count has the usual $c_L=c_R=n$ interpretation for the associated chiral factors. Identifying a single compact microscopic Virasoro CFT at nonzero $t$ also requires a common conformal spacetime structure across the branches. The finite velocity intervals here resolve several distinct slopes per chirality already at leading order. The band calculation gives no dynamical mechanism locking them. The original conjecture sums over unitary CFT factors that may have different propagation speeds. Its application to the microscopic trimer still requires fixed-coupling infrared stability and identification of these factors. [Latorre and Sierra, Eq. (3) and discussion](https://arxiv.org/pdf/2403.17242#page=2)
