# Removing the rank bias at a physical cut

**[proved]** We finish the [tagged contact theorem](README.md).
Use the cut sum $\tau$ and the annihilation constraints (7) of
[RANK](RANK.md). The rank projection $P_j$ need not commute with
a particle transfer through the cut. We prove that its position in
rank nevertheless becomes immaterial to each local matrix element.

Fix a positive internal contraction $B_0$. For a local, number-preserving
physical fermion polynomial $O$ put

$$
                       \phi_j(O)=\tau(P_j O B_0).
$$

All rank indices run over $\mathbb Z$ in the pointed limit.
We show that this quantity is constant in $j$. By linearity it
suffices to take $O$ of definite left charge $d$. The proof first
constructs many independent occupied orbitals almost evenly split
between the two sides. Their number fluctuations smooth any local
rank dependence. We give the details because a direct replacement
of a conditional contact probability by a bulk density would assume
the desired conclusion.

## Pairs crossing the cut

Let $k_F=\pi\rho\in(0,\pi)$. The full Fermi projection has kernel
$\Pi(x,y)=\sin(k_F(x-y))/[\pi(x-y)]$ off the diagonal. For integers
$1\le A<T$ take the normalized packets on opposite sides with
components

$$
 l(-a)=\frac{e^{-i k_F a}}{\sqrt{D a}},\qquad
 r(b)=\frac{e^{i k_F b}}{\sqrt{D b}},\qquad
 D=\sum_{a=A}^T\frac1a,\qquad A\le a,b\le T
$$

and zero elsewhere. Then $|\langle l,\Pi r\rangle|\to1/2$ as
$T/A\to\infty$, also for arbitrary large $A$. Indeed the
nonoscillating term has magnitude

$$
       \frac{1}{2\pi D}\sum_{a,b=A}^T
                              \frac1{\sqrt{ab}(a+b)}.
$$

The sum differs from the corresponding double integral by $O(1)$
by monotonicity and the bounded edge integrals. In logarithmic
coordinates the integrand with the differentials is
$[2\cosh((u-v)/2)]^{-1}\,du\,dv$. This kernel has integral $\pi$
and finite first moment in the difference. Thus the sum is
$\pi\log(T/A)+O(1)$. The other term contains
$e^{2ik_F(a+b)}$ and is $O_\rho(1)$ before division by $D$, by
Dirichlet summation in $a$ and summing the resulting
$C_\rho/[\sqrt{A b}(A+b)]$.

Rotate the right packet by a phase to make the matrix element
nonnegative. For $c=(l+r)/\sqrt2$ and $e=(l-r)/\sqrt2$ we then have

$$
 \langle c,\Pi c\rangle-\langle e,\Pi e\rangle\longrightarrow1.
$$

Since $0\le\Pi\le1$, the first orbital becomes occupied and the other
empty in the sense of RANK (7). More precisely
$\|a^\dagger(c)\|_j+\|a(e)\|_j$ tends uniformly to zero by that
equation and the support-independent bound (1) there.
For any fixed $k$ we can use $k$ disjoint such pairs outside the
support of $O$, with the errors simultaneously arbitrarily small.

## Smoothing in the label

Write $n(f)=a^\dagger(f)a(f)$ for a normalized packet, and define

$$
 Q=\prod_{i=1}^k n(c_i)[1-n(e_i)],\qquad
 M=\sum_{i=1}^k n(l_i),\qquad \Pi_m^M=1_{\{M=m\}} .
$$

In any fixed rank seminorm $\|1-Q\|_j\to0$ by telescoping the product,
using the annihilation constraints, the CAR and RANK (1). The
constants may depend on fixed $k$, never on packet lengths. Define
an adjusted rank projection
$R_u=\sum_{m=0}^k P_{u+m}\Pi_m^M$. It subtracts from the rank
the left occupancy of these pairs. Thus $R_u$ commutes with their
whole algebra. This follows directly from the rank shift of each
left creator and the identical shift of $M$. The right operators
shift neither. $O$ commutes with this pair algebra and shifts the
adjusted rank by $d$.

On the pair subspace picked by $Q$ each $c_i$ is occupied and each
$e_i$ empty. Therefore

$$
                  Q\Pi_m^M Q=b_m Q,\qquad
           b_m=2^{-k}\binom{k}{m}\quad(0\le m\le k).
$$

With $\psi_u(O)=\tau(R_u O B_0)$ this gives

$$
            \phi_j(O)=\sum_m b_m\psi_{j-m}(O)+o(1) .          \tag{1}
$$

Indeed $P_j=\sum_m R_{j-m}\Pi_m^M$. Insert $Q$ on both sides of
$\Pi_m^M$ and remove it after compression. The errors tend to zero
by Cauchy–Schwarz, the bound on $1-Q$, and expansion of each adjusted
projection into the finitely many original ranks. All these estimates
are uniform in $j$ at fixed $k$. The same formulas hold with $B_0=1$.

Let $t_u=\tau(R_u)$. We have $0\le t_u\le(k+1)C$ and
$\sum_m b_m t_{j-m}\le C+o(1)$ by (1) for the identity and RANK (1).
Cauchy–Schwarz gives $|\psi_u(O)|\le\|O\|\sqrt{t_u t_{u-d}}$.
In the difference between (1) at $j$ and $j+1$, move the shift to
the binomial coefficients. For $|m-k/2|\le k^{2/3}$,

$$
           |b_{m+1}-b_m|\le C k^{-1/3} b_m
$$

by the ratio of consecutive coefficients. Here the weighted sum of
$|\psi_{j-m}(O)|$ is bounded by $C\|O\|+o(1)$ by the two weighted
bounds on $t$. The tails, including a shift by one, cost at most
$C(k+1)\|O\|\exp(-c k^{1/3})$ by the binomial bound, for example
by optimizing the exponential Markov inequality with
$\cosh u\le e^{u^2/2}$. First send the packet errors to zero at
fixed $k$, then increase $k$. This proves

$$
                          \phi_j(O)=\phi_{j+1}(O).            \tag{2}
$$

## Wick reduction and the contact

Equation (2) extends to fixed-degree products of $\ell^2$ packets
by RANK (1). Let $b$ be any quasiparticle annihilator of RANK (7).
For admissible products the right annihilation identity
$\phi_j(F b)=0$ follows there by Cauchy–Schwarz. For its adjoint
on the left, split $b^\dagger$ into its two definite left charges
$r$. By (2) we may evaluate each corresponding term at rank $j+r$
instead of $j$. Commuting the projection back to rank $j$ then gives

$$
 \phi_j(b^\dagger F)=\tau(b^\dagger P_j F B_0)=0,
$$

again by Cauchy–Schwarz and RANK (7). Thus all vacuum normal-ordered
terms with a nonempty string vanish. The CAR give

$$
                \phi_j(O)=\tau(P_j B_0)\,\omega_\Pi(O),
$$

where $\omega_\Pi$ is the free Fermi sea. This calculation has used
only number-neutral products as arguments of $\phi_j$.

Exactly one cut of rank $j$ has its left site occupied, namely the
one immediately after particle $j$. Thus with $n_u$ the physical
site occupation at offset $u$,

$$
 \phi_j(n_0)=\langle B_0\rangle,\qquad
 \phi_j(n_0 n_1)=\langle A_j B_0\rangle.
$$

Both identities test bounded gap observables and hold before the
limit as well. Since $\omega_\Pi(n_0)=\rho$ and
$\omega_\Pi(n_0 n_1)=\rho^2-\sin^2(\pi\rho)/\pi^2$, we obtain

$$
       \langle A_j B_0\rangle=
       \left(\rho-\frac{\sin^2(\pi\rho)}{\pi^2\rho}\right)
          \langle B_0\rangle.                               \tag{3}
$$

In particular $\tau(P_j)=1/\rho$. No material average appears.
Every bounded internal matrix is a linear combination of four
positive contractions times its norm. The subsequence could have
been chosen using a different matrix, label and configuration at
each volume. A contradiction sequence therefore gives the uniform
conclusion stated in the [README](README.md), including over a
compact interval of densities.
