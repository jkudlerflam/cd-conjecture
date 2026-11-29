# Two Fermi pairs on the seven-state cut schedule at every cell length

November 29, 2026. **[Proved and independently checked, leading band.]** For
every fixed integer $n\ge3$, sufficiently large finite carrier mass in
the seven-state model permits **exactly four simple Fermi momenta with all
ten unordered pair sums distinct modulo $2\pi$**. All four crossings
belong to one isolated band. This construction gives two pairs as the cell
length grows. The proof of [selected cells on compatible finite rings](../../d7_campaign_20261129/NONZERO_PORT.md)
has its own explicit coupling inequalities. Proliferation of pairs,
uniform many-cell matching and the interacting infrared theory remain open.

Researcher `/root/spectral_flow_29` introduced the physical cut and
two-field implicit equations. Auditor `/root/path_auditor_29` independently
derived their Jacobian, found the Fourier valuation proving the exact root
count, and constructed the two real and one imaginary physical variations
that separate every pair sum. The researcher independently checked the
valuation and variations. Both agents are GPT-6.2 Astra with max reasoning.
The transfer researcher and manager checked the endpoint moments. These
are AI derivations and checks. [Researcher's construction](../flow/README.md)

## Literal inputs and scale

The physical letters are $L_0,L_1,R_0,R_1,W,A,B$. Take equal real A/B
hopping, opposite-sign equal-magnitude ports and the same rightward
conversion of the November 28 bond. The two active clocks start at
$(n,0)$; conversions have indices $0,\ldots,n-1$. The common carrier
onsite correction is scalar at the formal order considered. The vacuum
clock distribution is

```
P_j = 2 sin²[π(j+1)/(n+2)]/(n+2),  j=0,..,n
γ_i = sum_{j>i} P_j,    ℓ_i = sum_{j≥i+2} P_j,    r_i = sum_{j≤i} P_j.
```

The six real physical controls give
$M_{ii}=\mu+\eta\gamma_i$ and
$M_{i,i+1}=\kappa_L\ell_i+\kappa_Rr_i$, with the conjugate below
the diagonal. All other entries vanish. Write $w>0$ for the real walk
strength, $a=\Delta+2w\cos[\pi/(n+2)]$,
$u=(w/(2a))^2$, $s_a=4u/(2a)^3$, and
$W=\lambda^2g^2P_0P_n$. The normalized symbol below is in units
$Ws_a$. The microscopic L1 and R1 field coefficients are
$Ws_a(\mu+\eta)$ and $Ws_a\mu$, and the microscopic swap
coefficients are $Ws_a\kappa_L,Ws_a\kappa_R$. The carrier mass and
every weak coefficient can depend on $n$ and are fixed before the chain
length limit. [Physical controls](../../unbounded_minimality_20261128/restricted/TEAM_A_CONTROLS.md)
and [leading onsite cancellation](../../unbounded_minimality_20261128/audit/TEAM_A_N3_AUDIT.md)

For $z=e^{ik}$, write $H=M+zT+z^{-1}T^t$ in these units. The physical
transfer has the uniform-in-$k$, fixed-$n$ entry expansion

```
T_ij = −u^(n−1−i+j) [ C_(n−i,j)/4 + O_n(u) ],
C_pq = (2p+2q+2)! / [(2p+1)!(2q+1)!].
```

The bracket is real analytic in $u$ near zero. Indeed the time
convolution of two endpoint-to-$p$ kernels on the path begins with
$w^{2p}t^{2p+1}/(2p+1)!$. The product at distances $n-i,j$
integrated against $e^{-2at}$ gives the stated coefficients and the
path adds only even powers of $w/(2a)$. Equivalently the finite grid
resolvent has a convergent Neumann expansion there. In particular
$T_{n-1,0}=-1+O_n(u)$. The full-grid rational check in
[check.py](check.py) uses the original orientation of the source.

## A physical schedule cancelling the first two harmonics

Take real $\kappa_L=1,\ \kappa_R=-\ell_0/r_0$. The projected
$0,1$ link is exactly zero. Each remaining
$b_i=\ell_i-(\ell_0/r_0)r_i$, $1\le i\le n-2$, is strictly
negative by strict monotonicity of the profiles. In the gauge
$D^*HD$, $D=\operatorname{diag}(1,z,\ldots,z)$, the large-carrier-mass
limit $u=0$ is a real, connected Jacobi path $H_*$ ordered
$1,2,\ldots,n-1,0$. Its seam is $-1$. Let $d_q$ denote the Laurent
coefficient of $z^q$ in $\det H$. For real controls $d_{-q}=d_q$.

The only order-$u$ term contributing to $d_1$ is
$T_{n-1,1}=-5u+O_n(u^2)$. The entry $T_{n-2,0}$ loses its phase
in this gauge. With $\tau=\mu+\eta\gamma_0$, the path cofactor gives

```
(d1/u)(0,τ,η) = −5 adj(H*)_(1,n−1)
               = −5(−1)^(n−2) τ ∏_{i=1}^{n−2} b_i .
```

At $u=\tau=0$, $d_0=-\det(B-\eta Q)$, where $B$ is the
zero-diagonal path on $1,\ldots,n-2$ with its same links and
$Q_{ii}=\gamma_0-\gamma_i>0$. This follows by expanding the last
site and seam in the path determinant. Every eigenvalue $\eta_*$ of
$Q^{-1/2} B Q^{-1/2}$ is simple, including the one-site problem at
$n=3$. Thus the Jacobian of $(d_0,d_1/u)$ in
$(\tau,\eta)$ is nonsingular there. For sufficiently small $u>0$,
the real analytic implicit solutions give $d_0=d_1=0$ exactly with
only those two fields varied. At the limiting tuple $H_*$ has a simple
zero and all other eigenvalues bounded away from zero at fixed $n$.

## Why the full determinant has exactly four zeros

Use the ungauged determinant so that the powers on field and swap entries
are zero. In a permutation term let $P,N,Z$ be the rows using $zT$,
$z^{-1}T^t$, $M$, respectively. Set $e_i=i-\sigma(i)$ and
$q=|P|-|N|\ge1$. Since $\sum_i e_i=0$, the minimal power paid by
the two transfer factors in that term is

```
C = (n−1)q + ∑_(i in Z)e_i + 2∑_(i in N)(n−1+e_i)
  ≥ (q−1)n + 2|N|.
```

Here $e_i\ge-1$ on the tridiagonal background, and $e_i\ge-(n-1)$
always. The fitted fields stay bounded; a vanishing entry can only raise
this valuation. For $q=2$, equality at power $n$ requires $N$
empty and $e_i=-1$ for every background factor. Row 0 has its forward
link cut and row $n-1$ has no forward link. These must be the two
transfer rows, leaving exactly columns $0,1$ for them. The resulting
leading coefficient is, up to the permutation sign,

```
u^n (∏_{i=1}^{n−2} b_i) [C_(n,0) C_(1,1) − C_(n,1) C_(1,0)] / 16 .
```

It is nonzero since $C_{p,1}/C_{p,0}=(2p+4)(2p+3)/6$ increases
strictly. No field coefficient occurs in it. For every $q\ge3$
the bound gives $d_q=O_n(u^{2n})$ or smaller. Consequently
$\det H/(2d_2)\longrightarrow\cos(2k)$ in $C^1$ on the circle
along the actual field schedule. The degree at fixed $n$ is bounded,
which justifies differentiating the remainder. Uniform nonvanishing
off four short root arcs and uniform strict monotonicity inside each
give exactly four simple zeros. They tend to
$-3\pi/4,-\pi/4,\pi/4,3\pi/4$. A uniform spectral gap separates
the other $n-1$ eigenvalues for sufficiently small $u$ at fixed $n$.

The leading branch slope has magnitude of order $u^n$ in the
normalized symbol, hence $Ws_a u^n$ in physical energy per cell
momentum. Each fixed $n$ has a finite positive speed. The constants in
these orders and the required mass threshold can depend on $n$. The
exact physical swap ratio on the real cut is
$\ell_0/r_0=(1-P_0-P_1)/P_0\sim(n+2)^3/(2\pi^2)$.

## Splitting all ten pair sums with the existing physical controls

Let $F(k)=\det H(e^{ik})$. At the limiting real tuple,
$F_\mu=\partial_\mu\det H_*$ is a nonzero constant, the product of the
nonzero eigenvalues. Varying $s=\mathrm{Re}\,\kappa_L$ creates a
link $\ell_0 z$ at $(0,1)$ in the gauge. The path-end cofactor
$C_*={\rm adj}(H_*)_{1,0}$, up to sign the product of all path
links, is nonzero. The other changes from $s$ are real links of
the open path. Therefore the limiting derivatives are

```
F_s(k) = A+2 ℓ0 C* cos(k),      F_µ(k) = B,     B≠0 .
```

At real coefficients both are polynomials in $x=\cos k$. At fixed
$n$ their coefficients converge. Thus $F_s/F_\mu$ converges with
its $x$-derivative to a nonconstant affine function and is strictly
monotone on $[-1,1]$ for sufficiently small $u$. At the two positive
simple roots $0<\theta_1<\theta_2<\pi$, the two rows
$-(F_\mu,F_s)/F_k$ are consequently independent. The real parameters
$(\mu,s)$ move $(\theta_1,\theta_2)$ through an open neighborhood.
Choose an arbitrarily small change avoiding accidental equalities of
the pair sums of $\{\pm\theta_1,\pm\theta_2\}$. Each avoidable
equality is a proper linear congruence in the two angles; the only
one with identical coefficient vectors is
$\theta_1-\theta_1=\theta_2-\theta_2$.

Now vary the physical $v=\mathrm{Im}\,\kappa_L$. At the limiting
tuple the new projected cut link is $i\ell_0 z$, with its conjugate
below. Every other imaginary link has zero first-order determinant
change on the real open path. Hence $F_v(k)=-2\ell_0 C_*\sin k$
there. For every nearby real tuple the phase derivative is an odd
trigonometric polynomial since conjugation exchanges $(k,v)$ and
$(-k,-v)$. Its quotient by $\sin k$ is a polynomial in
$\cos k$ converging uniformly to the displayed nonzero constant,
including its endpoint extensions. It has one strict sign for all
$0<k<\pi$ at the chosen sufficiently nearby finite tuple.

The positive simple roots have opposite $F_k$ signs and acquire
opposite, nonzero angular drifts $-F_v/F_k$. A negative partner
has the same drift as its positive partner since both derivatives
are odd. The two zero opposite-pair sums therefore split at first
order in $v$. The remaining separations were strict, and all four
simple zeros persist with no additional zeros under small $C^1$
perturbations. A sufficiently small nonzero finite $v$ completes
the construction. It reuses a physical LL swap quadrature and adds
no new onsite state or bond transition.

The parameter ordering is existential for each fixed $n$. No uniform
weak-coupling or momentum margin has been deduced. Higher-order
interactions, a many-cell elimination and compact Virasoro identification
are outside this leading calculation. The modified nine-state express
path is not used.
