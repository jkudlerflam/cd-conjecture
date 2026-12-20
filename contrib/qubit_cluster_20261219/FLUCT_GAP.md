# What pressure saturation forces on the fluctuation modes

**[Proved.]** In the symmetric qubit gas use the assumptions of
[the pressure correction](FLUCT_PRESSURE.md), with pressure
deficit $o(\lambda^3/(BZ))$ and translation invariance up to a
number phase. Work along converging subsequences as there.
Let $S$ be dyadic with $S/Z\to R\ge1$, $J=\lfloor1/\lambda\rfloor$,
and write $n$ for the count on $SJ$ sites. Use the same
nearest-density assignment to branches and the limiting
excitation states $\gamma_i=a_i\sigma_i$ as in
[the cell estimate](FLUCT_CELLS.md). Omit zero weights.
All constants below are independent of $R$. The limits in
$\lambda$ are always taken at fixed $R$ before increasing $R$.

For any occupied branch and also the zero branch at
$w=0,\beta\ge c>0$,
$$
 \limsup_{\lambda\to0}
   \mathbb E\left[1_i\min\left\{D,\frac{(n-S p_i)^2}{S}\right\}\right]
                         \le C\log(2+R)                            \tag{FG1}
$$
for **every** finite $D$. The centring uses the actual parameters.
On any vacuum branch with $m_i^*>0$, $n$ is tight on that
branch at fixed $R$. No moment bound is asserted for tails
escaping the limit in (FG1).

For the occupied branch put $A=A_i^*>0$, $t=t^*$ for
the limiting temperature parameter and $q_j=\pi j/R$,
$j\ge1$. Let $\Omega_v$ be the independent oscillator
Gibbs state at temperature $v>0$ for the mode Hamiltonians
$$
    H_j=h q_j^2 N_j+\tfrac A2(X_j^2-1),
    \qquad X_j=b_j+b_j^\dagger .
$$
Here the modes are the nonconstant real Neumann cosines.
For $v=t$ if $t>0$ and $v=R^{-1/2}$ if $t=0$,
$$
              a_i D_{\rm rel}(\sigma_i\Vert\Omega_v)
                        \le C_t\sqrt R\log(2+R).                  \tag{FG2}
$$
At fixed positive $t$ the right side can be replaced by
$C\log(2+R)/t$. These bounds hold also for the restriction
to any finite set of modes.

## Retaining the block count

In (FC2) of the cell estimate retain the nonnegative
square of the total count that was dropped on a positive
branch. Its coefficient before $(n-S p_i)^2/S$ is
$Q''(p_i^*)/2-o(1)$, bounded below by a positive
constant. In detail, with $M$ cells of $s=S/M$ units,
$$
 \frac1s\sum_l(j_l-s p_i)^2
   =\frac{(n-S p_i)^2}{S}
       +\frac1s\sum_l(j_l-n/M)^2.
$$
The second part gives the same contrast terms as before.
On the zero branch at $w=0,\beta\ge c$, the leading
cell polynomial is at least $2bc\,j_l^2/s$ and the
normal-ordering correction tends to zero on the selected
cells. This gives the same additional bound by the total
square without a contrast term. On a massive zero branch
the tightness follows already from the positive linear
cost of $n$ on the good event in the
[vacuum estimate](FLUCT_CELLS.md#the-vacuum-branch).
The expected cell potential is bounded at fixed $R,M$
and the omitted event has probability tending to zero.

Pass first to a subsequence attaining the limsup in
(FG1). For each fixed $M$ the clip is bounded, so imposing
the good-cell event in that calculation changes its
expectation by $o(1)$. The retained term is common to all
resolutions. The rest of the proof of
[(FC5) and cutoff removal](FLUCT_PRESSURE.md#removing-the-resolution-cutoff)
therefore applies without a change. In the resulting upper
bound on $R D_{\rm press}$ subtract this retained term
times its positive coefficient, and retain all the gaps
in the final oscillator Gibbs inequalities.

To make the budget explicit write $\mathcal H_i$ for the
sum of the oscillator Hamiltonians at the limiting branch
parameters, without the extra constant $-A_i^*/2$ in (FC5).
Let $\Phi_i(t)$ denote its exact log partition function
times $t$, interpreted at zero as minus its ground energy.
The gap
$$
       \Phi_i(t)-t\mathcal S(\sigma_i)
                    +\operatorname{Tr}\sigma_i\mathcal H_i
$$
is nonnegative. Also $\Phi_i(t)\le R F_i$ by the decreasing
integrand, and
$D_{\rm press}=\sum_i a_i(F_i-d_i)$ by pressure saturation.
Here $F_i=F(m_i^*,A_i^*,t)$ and $d_i$ is the scaled
pressure offset in (FC5). The weights agree for every block
limit with the specified density limit. Hence the sum
of the weighted gaps **and** the additional clipped term
is bounded by $C\log(2+R)$, including the bounded constants
$A_i^*/2$. This proves (FG1) and the gap estimate.
The latter also holds without the extra term, on any
original subsequence.

## The Gibbs reference

At each fixed $R$, the oscillator representation is on
the same Fock space. Indeed the squeeze parameters are
$O_R(j^{-2})$ in the tail by
[the mode diagonalization](FLUCT_BAND.md#optimizing-the-finite-mode-trial).
The products of the transformed tail vacua converge since
the overlap deficit is quadratic in those parameters.
Taking finite products first on finite-particle vectors
of finite mode support gives a strong limit, and doing
the same for the inverses gives its inverse. The constant
energy sum and the thermal partition product converge by
the same dispersion formula. The finite energy and entropy
of the limiting states were checked in the cutoff removal.
Equivalently one may use finite sets of modes since
subadditivity and the complementary oscillator bounds
give the same gap bound on any such set.

For $t>0$ the gap is exactly $tD_{\rm rel}$.
At $t=0$ and any $v>0$ use nonnegative entropy to bound
$v D_{\rm rel}$ by the ground excess plus
$\Phi_i(v)-\Phi_i(0)$. On the occupied branch the latter
is at most $C R v^2$ by comparison with
$E(q)\ge \sqrt{2Ah}\,q$ in the thermal integral.
Taking $v=R^{-1/2}$ proves (FG2).

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.

## Many disjoint quadrature tests

Use the unitary dilation of the mode space to $(0,R)$.
Thus $v$ on $(0,R)$ becomes $\sqrt R\,v(R\,\cdot)$
on $(0,1)$. Let $P_\perp$ remove the constant, and
take real functions $f_1,\ldots,f_k$ with disjoint
supports, $\|f_l\|_2\le C$, $k\ge cR$.
For every fixed positive limiting occupied weight,
$$
 \frac1k\sum_{l=1}^k
 \left[\operatorname{Tr}\sigma_i e^{iX(P_\perp f_l)}
       -\exp\left(-\frac12\sum_{j\ge1}
              s_v(q_j)|\langle e_j,f_l\rangle|^2\right)\right]
                                     =o_{R\to\infty}(1),          \tag{FG3}
$$
where $e_j(y)=\sqrt{2/R}\cos(q_jy)$ here and
$$
   s_v(q)=\frac{h q^2}{E(q)}\coth\frac{E(q)}{2v},\qquad
   E(q)=\sqrt{h q^2(h q^2+2A)} .
$$
The functions may vary with $R$. One can replace $v$ by
$t$, taking the hyperbolic cotangent factor equal to one at
$t=0$. Indeed $0\le s_v-s_0\le 2v/(h q^2+2A)$.

In the reference state the jointly commuting $X_j$ have
independent centred Gaussian laws of variances $s_v(q_j)$.
For instance in the rescaled mode, normal ordering
$\exp(iu(b+b^\dagger))$ gives $e^{-u^2/2}$ times
$\exp(iu b^\dagger)\exp(iu b)$. Thermal geometric weights
give factorial moments $j!\bar n^j$, hence the additional
factor $\exp(-u^2\bar n)$ with
$\bar n=(e^{E/v}-1)^{-1}$. Undoing the squeeze gives
the stated variance. These variances are bounded uniformly
in $R$.

First retain finitely many modes. In reference standard
Gaussian coordinates, either real component of the
average of the $k$ exponentials has Lipschitz constant
$L\le C/\sqrt k$. Indeed synthesis from the functions
$f_l$ has bounded operator norm by disjointness. Removing
the constant, projecting to finitely many modes and
multiplying by the square roots of the variances preserve
this bound up to a constant. The derivative coefficients
have Euclidean norm at most $1/\sqrt k$.

For a component $Y$ the reference log moment of
$r(Y-\mathbb E Y)$ is at most $\pi^2 r^2 L^2/8$.
To see this, subtract an independent copy by Jensen and
interpolate the two independent Gaussian vectors by
$G_\theta=G\cos\theta+G'\sin\theta$, $0\le\theta\le\pi/2$.
Apply Jensen to the integral of
$\nabla Y(G_\theta)\cdot\dot G_\theta$, using independence
of $G_\theta,\dot G_\theta$. Now measure this bounded
component. By [Müller-Hermes and Reeb, Theorem 1](https://arxiv.org/pdf/1512.06117)
its relative entropy is bounded by (FG2) divided by $a_i$.
One can apply that theorem to finite bins of the component,
then take the mesh to zero in the expectation and exponential
moment. The classical entropy inequality and optimization
in $r$ bound the expectation difference by
$C\sqrt{D_{\rm rel}/k}=o(1)$. Finally let the number
of retained modes increase. The quadrature exponentials
converge strongly, as can be checked first on exponential
vectors. This proves (FG3).
