# Balanced physical swaps and prescribed reciprocal Fermi momenta

November 29, 2026. **[Proved, independently checked]** Fix the original seven-state physical bond, unbiased clock, equal real charged paths, balanced ports and weak energy unit $Ws$ used in the [large-mass expansion](LARGE_MASS.md). For every fixed $n\ge3$, two fields and an explicitly fixed pair of real physical swaps can place the four Fermi points at **any prescribed** $\pm\theta_1,\pm\theta_2$ with $0<\theta_1<\theta_2<\pi$, for every sufficiently large finite mass. Their magnitude ratio is $1+O(1/n)$. On the subsequence $n=4j$ the two physical magnitudes can be **exactly equal**. One further change of the phase of a single swap separates all ten momentum-pair sums for a suitable choice of the reciprocal angles and preserves both swap magnitudes exactly. This theorem has two modes at every cell length.

## A cut away from the midpoint

For a cut $c$ satisfying $0\le c\le n-2$ and $d=c+1<n-1-c$, take $\kappa_L=1$, $\kappa_R=-\ell_c/r_c$. Then $b_i=\ell_i+\kappa_R r_i$ vanishes only at $i=c$. In the gauge with diagonal 1 on $L=\{0,\ldots,c\}$ and $z$ on $R=\{c+1,\ldots,n-1\}$, $z=e^{ik}$, the limit $u=0$ is a real Jacobi path. It runs through $c+1,\ldots,n-1,0,\ldots,c$, with seam $-1$ and the actual uncut links. Write $A_L,A_R$ for its two diagonal blocks including the two fields, $A_L'$ for $A_L$ with site 0 removed, and $A_R'$ for $A_R$ with site $n-1$ removed. An empty determinant equals one.

In this gauge each forward hopping entry carried by a row in $R$ and column in $L$ has no phase. A forward entry within one side has phase $z$. A forward entry in $L$ from $R$ has phase $z^2$ and costs at least $u^n$. The smallest power for a within-$L$ entry is $n-1-c$. The smallest within-$R$ entry is unique, at $(n-1,c+1)$ with power $d$. Thus for real coefficients the first Laurent harmonic $d_1$ of the determinant satisfies

$$
(d_1/u^d)_{u=0}
 =\mathrm{const}_{n,c}\,\bigg(\prod_{i=c+1}^{n-2}b_i\bigg)\det A_L,
 \qquad \mathrm{const}_{n,c}\ne0.
$$

The determinant cofactor closes the right path, leaving the left block. All phase-independent corrections are analytic in $u$ and cost at least one further power in this coefficient. In the limit the constant term is

$$
d_0(0)=\det A_L\det A_R-\det A_L'\det A_R'.
$$

To solve both equations at $u=0$, set $\mu=0$ initially and choose any eigenvalue branch of each of $A_L$ and $A_R'$. Both Jacobi matrices are irreducible, including the one-site cases. Their eigenvalues are simple. By the Hellmann–Feynman formula the derivative of any left branch in $\eta$ is at least $\gamma_c$, and the derivative of any right branch is at most $\gamma_{c+1}$. Their difference has derivative bounded below by $\gamma_c-\gamma_{c+1}=p_{c+1}>0$, hence they coincide at one and only one finite $\eta_*$. Choose $\mu_*$ to remove their common eigenvalue. At that point $\det A_L=\det A_R'=0$ with independent gradients in $(\mu,\eta)$. Also $\det A_L'\ne0$, because an eigenvector of a connected Jacobi path has nonzero endpoint amplitude. The two gradients of $d_0(0)$ and $(d_1/u^d)(0)$ are consequently independent.

For the prescribed angles, apply the analytic implicit-function theorem to

$$
D(\theta_1),\qquad
\frac{D(\theta_2)-D(\theta_1)}{2u^d(\cos\theta_2-\cos\theta_1)},\qquad
D(k)=\det H(e^{ik}).
$$

At $u=0$ their analytic extensions are $d_0(0)$ and $(d_1/u^d)(0)$. Higher harmonics have order at least $u^n$, by the [permutation bound](LARGE_MASS.md). The two fields therefore give both prescribed positive roots exactly at each small $u>0$. The second harmonic satisfies $d_2/u^n\to L_c\ne0$ by the factorial minor on rows $n-c,1$ and columns $0,c+1$, while every $d_q$ for $q\ge3$ is $O_n(u^{2n})$. The two root equations determine $d_0/d_2$ and $d_1/d_2$ up to vanishing errors. In particular

$$
D(k)/d_2\ \longrightarrow\ 4(\cos k-\cos\theta_1)(\cos k-\cos\theta_2)
\quad\text{in }C^1.
$$

The four prescribed simple roots exhaust the circle. At the unperturbed target the irreducible Jacobi path has a simple zero level, so a single band supplies all four points.

For all $n\ge3$ take $c=\lfloor(n-3)/2\rfloor$. Write $N=n+2$. When $n=2m+1$ the swap magnitude ratio is $[1-2p_m]^{-1}=1+4/N+O(N^{-2})$. When $n=2m$ it is $(1+p_m)/(1-p_m-2p_{m-1})=1+8/N+O(N^{-2})$. The formula follows by reflecting the normalized clock probabilities about their center. These ratios remain valid under the phase-only perturbation below. On odd $n$, a near-midpoint choice with $d$ the largest odd integer at most $(n-1)/2$ also has ratio $1+O(1/n)$. In that case $A_L$ and $A_R'$ both have odd sizes and zero diagonal at $\mu=\eta=0$, giving an explicit common starting eigenvalue zero. The fitted fields are $O_n(u)$ near that seed.

## Equal swap magnitudes on an infinite subsequence

Take $n=2m$ with $m$ even and cut the exact midpoint $c=m-1$. Use the real swap coefficients $\kappa_L=1$, $\kappa_R=-1$. Reflection of the clock weights gives $b_{n-2-i}=-b_i$. Thus the products of internal links obey $P_R=(-1)^{m-1}P_L=-P_L$, both nonzero. This time the lowest within-side forward entries $(m-1,0)$ and $(n-1,m)$ both cost $u^m$. Their coefficients from the physical transfer are $-C_{m+1,0}/4$ and $-C_{1,m}/4$ respectively. In the real path, the end-to-end cofactors are the oriented product of the internal links times the determinant of the opposite block, with the same cofactor sign for the two blocks of size $m$.

Write $B_L,B_R$ for the two blocks at $\mu=0$, and $E(\eta)$ for the top eigenvalue of the whole connected path at $u=0$. Its off-diagonal signs can be made positive by a diagonal sign gauge. Its top eigenvalue strictly exceeds the top of either proper subpath. At $\mu=-E(\eta)$ the sign of the leading first harmonic, up to one constant sign common to all $\eta$, is the sign of

$$
C_{m+1,0}\det(EI-B_R)-C_{1,m}\det(EI-B_L).
$$

For large positive $\eta$, every left diagonal slope exceeds every right slope, and $E=\lambda_{\max}(B_L)+O(1)$ by the norm-one seam. Thus $\det(EI-B_R)=\Theta(\eta^m)$ while $\det(EI-B_L)=O(\eta^{m-1})$. The two roles reverse for large negative $\eta$. Choose two finite field values $-H,H$ giving opposite strict signs.

For each $\eta\in[-H,H]$, at small positive $u$ set $\mu$ equal to minus the highest eigenvalue at the first prescribed momentum $\theta_1$ in the zero-common-field symbol. This field is continuous in $\eta$ and converges uniformly to $-E(\eta)$. The determinant at $\theta_1$ vanishes exactly. The difference $D(\theta_2)-D(\theta_1)$ at the two field endpoints has opposite signs for small $u$, since its leading term is $2d_1(\cos\theta_2-\cos\theta_1)$ of order $u^m$. The intermediate value theorem gives both target momenta. The compact field interval keeps higher-harmonic estimates uniform, and the second-harmonic minor for the single cut is independent of both fields. The same normalized quadratic limit above gives exactly four simple roots. This proof allows the solution in $\eta$ to depend on $u$ without assuming differentiability of that solution.

## Phase-only separation

Choose $\theta_1=\pi/5$ and $\theta_2=2\pi/3$. In units $2\pi/30$ the four reciprocal momenta are $\pm3,\pm10$, whose unordered pair residues are $\pm6,\pm20,\pm13,\pm7,0,0$. Only the opposite pairs agree. Rotate the phase of the RR swap by $\kappa_R\mapsto\kappa_R e^{it}$. Both physical swap magnitudes retain their prescribed values. At the limiting cut, the imaginary first variation opens the link between the path endpoints $c,c+1$. In the cut gauge its momentum-dependent part is $i\kappa_R r_c z$ there and its Hermitian conjugate on the reversed link. The other imaginary variations on the path have zero first-order contraction against the real symmetric adjugate. Hence $\partial_t D(k)$ tends to a nonzero real constant times $\sin k$, with constant proportional to the product of the uncut path links and the seam. It has the same strict sign at the two positive roots. The two momentum derivatives there have opposite signs by the quadratic limit. Reality at $t=0$ makes both $\partial_t D(k)$ and $\partial_k D(k)$ odd, so the two members of each reciprocal pair drift together with the same velocity in $t$, and the two pairs drift in opposite directions. Small nonzero phase separates the two formerly equal sums while preserving every other strict separation. The resulting four roots need no longer equal their initially prescribed angles.

The reciprocal tuning can still be very delicate. In units $Ws$ the second determinant harmonic has size $\Theta_n(u^n)$, and the isolated band velocity on the unperturbed schedule has that scale. Exact equality of the two complex swap magnitudes does not control the relative sizes of their real and imaginary components or of all microscopic energies. [Six-flavour check](flow/BALANCED_EXAMPLE.md) · [Independent proof](audit/BALANCED_CUT.md)

## A uniform momentum margin with explicit chirality

Write $L_c=\lim d_2/u^n\ne0$ at the real cut, and $S_c\sin k=\lim\partial_t D(k)$ for the RR rotation. The coefficient $S_c$ is nonzero and depends on the cut and path links alone. Both limits are uniform over the bounded fields in use because the two leading cofactors are field-independent. Choose the phase as

$$
t_n(u)=\frac{L_c}{16 S_c}u^n .
$$

At each fixed $n$, the reciprocal determinant divided by $L_c u^n$ tends in $C^1$ to the quadratic in $\cos k$ above. The phase Taylor remainder divided by this scale is $O_n(t_n^2/u^n)=O_n(u^n)$. The resulting chiral determinant converges in $C^1$ to the same function for every cell length,

$$
4(\cos k-\cos(\pi/5))(\cos k+1/2)+\tfrac{1}{16}\sin k .
$$

Using $v=\tan(k/2)$ gives a quartic over $\mathbb Q(\sqrt5)$ after multiplication by $(1+v^2)^2$. Four disjoint rational sign brackets saturate its degree. Their images on the unit circle certify minimum chord distance greater than $1.175$ between roots and greater than $0.0477$ between the ten unordered pair products. [Exact verifier](limiting_margins.py) · [Rational bounds](limiting_margins.json)

By choosing $u>0$ sufficiently small separately at each fixed $n$, the actual leading symbol therefore has four simple Fermi points with minimum root chord greater than 1 and minimum pair-product chord greater than $1/25$ **uniformly across the chosen sequence**. On $n=4j$ these memberships retain equal physical swap magnitudes exactly. The angular margins are dimensionless. The bandwidth, Fermi velocities, microscopic phase and permitted coefficient errors can shrink rapidly.
