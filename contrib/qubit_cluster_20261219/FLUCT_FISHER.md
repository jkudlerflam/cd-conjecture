# An interval determinant at a linear zero with a matrix jump

**[Proved.]** For the two by two symbol of
[(LID2)](FLUCT_DET.md) and every fixed $0\le u<1$,
$$
 \mathcal E_L(G)
    =\left(\tfrac12+2 v^2\right)\log L+O_u(1),
       \qquad v=\frac{\operatorname{arctanh}u}{\pi}.             \tag{LIH1}
$$
All lengths $L\ge2$ are allowed. This is a direct calculation
for this symbol. The usual scalar power for a pure singularity
is discussed by [Basor and Widom, pp. 2–4](https://arxiv.org/pdf/math/0205198).
Their continuum theorem requires a strict inequality on
the real part of the exponent sum. Here it is exactly one.
We prove the endpoint estimate by retaining unit-length
cells of the **continuum** interval with their full Hilbert
space, then calculating two scalar Toeplitz determinants.

## Grouping the interval

Normalize by constant congruence to
$R=G_\infty^{-1/2}G G_\infty^{-1/2}$. Set
$N=\lfloor L\rfloor$, $b=L/N$. Partition the line into
cells of length $b$, using centred local coordinate
$x\in(-1/2,1/2)$ after unitary dilation. Fourier series
in the cell label give the operator symbol $\Phi(\theta)$
on $\mathcal H=L^2(-1/2,1/2)\otimes\mathbb C^2$ which acts
by the following two by two blocks,
$$
 e^{i(2\pi j+\theta)x}\otimes z
  \ \longmapsto\
 e^{i(2\pi j+\theta)x}\otimes R((2\pi j+\theta)/b)z,\qquad
     -\pi\le\theta\le\pi,\quad j\in\mathbb Z .
$$
This follows by grouping plane waves at the same cell
frequency, with orthonormality of the displayed cell modes.
The choice of cell origin only translates the interval.
Write $P$ for the projection onto the $N$ cells, $Q=1-P$,
and $T(\Phi)=P\Phi P$ on their range, using the full
multiplier also for the convolution in cell coordinates.
The expression (LID3) is exactly
$$
 E_N(\Phi)=\log\det{}_2 T(\Phi)
    -N\int_{-\pi}^{\pi}\log\det{}_2\Phi(\theta)
                                      \frac{d\theta}{2\pi}.       \tag{LIH2}
$$
Indeed the first operators are unitarily equivalent and
the integral sums over the displayed frequency intervals.

The function $\Phi-I$ belongs to periodic $H^1$ with
values in Hilbert-Schmidt operators, with bounds uniform
in $1\le b\le2$. In the ordinary Fourier basis the
diagonal-block differences decay as $O(1/|j|)$, their
derivatives as $O(1/j^2)$, and the conjugating multiplier
$e^{i\theta x}$ has bounded derivative. The $j=0$ block
is continuous with bounded one-sided derivatives.
At the endpoints the blocks reindex, giving the same
operator. Near zero only this one block degenerates.
In particular
$$
               \Phi(\theta)\ge c_u |2\sin(\theta/2)|I .
$$

## Two bounded changes of the determinant

Here are the estimates used below for positive operator
symbols $\Psi$ with the same lower bound and
$\Psi-I$ bounded in the preceding $H^1$ norm. Constants
may depend on those bounds. On the cell interval define
$w_j=1/(1+\min(j,N-1-j))$ for $j=0,\ldots,N-1$.
Then
$$
 T(\Psi)\ge c w,\qquad
 \|w^{-1/2}P F Q\|_2+\|Q F P w^{-1/2}\|_2\le C_F                 \tag{LIH3}
$$
for any $F$ differing from a constant by an $H^1$
Hilbert-Schmidt function. Here $\|\cdot\|_2$ is
Hilbert-Schmidt norm. For the first inequality use the
scalar symbol $|2\sin(\theta/2)|$, whose coefficients at
$l\ne0$ are $-4/(\pi(4l^2-1))$ and whose value at zero
vanishes. In its difference form retain the exterior
terms as in [the two-cut estimate](FLUCT_BOUNDARY.md#across-both-cuts).
For the second, a shift by $l$ crosses at most $|l|$
positions, with reciprocal weights at most $|l|$ there.
Sum $l^2\|F_l\|_2^2$ for the nonconstant Fourier coefficients.

First conjugate $\Psi$ by $e^{tJ}$ for a smooth periodic
skew-adjoint $J$ of uniformly bounded finite rank with
smooth Hilbert-Schmidt derivatives. On a bounded parameter
interval this changes (LIH2) by $O(1)$. The integral is
invariant. For $T=T(\Psi_t)$ the derivative of the first
term is $\operatorname{Tr}[(T^{-1}-I)T']$, by the
regularized determinant differential or finite-dimensional
approximation. The commutator with $PJP$ contributes zero
by cyclicity on Hilbert-Schmidt products. The remaining
terms in $T'$ are
$$
             P J Q\Psi_t P-P\Psi_t Q J P.
$$
Each trace is bounded uniformly by (LIH3) since
$w^{1/2}(T^{-1}-I)w^{1/2}$ is bounded and the two
weighted factors are Hilbert-Schmidt.

Second consider a straight path $\Psi_t$ with the same
bounds and $F_t=\Psi_t^{-1}\dot\Psi_t$ uniformly in
$H^1$ of Hilbert-Schmidt operators. Then (LIH2) again
changes by $O(1)$. Indeed the difference derivative is
$$
       \operatorname{Tr}\big[T^{-1}P\Psi_t Q F_t P\big].          \tag{LIH4}
$$
To verify this, the bulk derivative is the integral
of $\operatorname{Tr}[(I-\Psi_t)F_t]$ times $N$, or
the trace of its cell compression. The product bound
justifies differentiation under the integral off the
single null point. Substitute
$T'=T P F_t P+P\Psi_t Q F_t P$ in the first derivative
and subtract. This leaves (LIH4), bounded by (LIH3).
These estimates also justify using the formulas on the
infinite-dimensional cell space.

## Reduction at zero frequency

For $e_\theta(x)=e^{i\theta x}$ let
$d_\theta=\langle e_0,e_\theta\rangle=\sin(\theta/2)/(\theta/2)$.
Near zero use the skew rotation
$$
 J(\theta)=\frac{\arccos d_\theta}{\sqrt{1-d_\theta^2}}
 \big(|e_0\rangle\langle e_\theta|-|e_\theta\rangle\langle e_0|\big)
       \otimes I_2 .
$$
The quotient extends smoothly at one. Use a smooth cutoff
equal to one near zero and vanishing before $\pm\pi$.
Since $e^J e_\theta=e_0$ near zero on the scalar modes,
the rotated symbol splits there into the constant-mode
block $R(\theta/b)$ and a complement uniformly bounded
below by a positive constant. This first operation costs
$O_u(1)$.

Let $U$ diagonalize
$\left(\begin{smallmatrix}0&i\\-i&0\end{smallmatrix}\right)$
with eigenvalues $1,-1$ in that order and set
$S=G_\infty^{-1/2} U$. On the constant-mode block take
the comparison symbol
$$
 \Psi_*(\theta)=
 \frac{\sqrt{1-u^2}}{b}\,
 S\begin{pmatrix}\phi_v(\theta)&0\\0&\phi_{-v}(\theta)\end{pmatrix} S^*,
 \quad
 \phi_v(\theta)=|2\sin(\theta/2)|
       \exp[-v(\theta-\pi\operatorname{sgn}\theta)] .
$$
Extend it by identity on the other modes. The leading
coefficients of $|\theta|$ agree on each side with
$R(\theta/b)$, since $\sqrt{1-u^2}\,e^{\pm\pi v}=1\pm u$.
Join the rotated symbol to this one by a straight path.
Near zero its constant-mode derivative in $t$ is
$O_u(\theta^2)$ and the frequency derivative of that
difference is $O_u(|\theta|)$. Thus $F_t$ there vanishes
as $O_u(|\theta|)$ with bounded one-sided frequency
derivative. On the complement near zero, and everywhere
away from zero, the inverse is uniformly bounded and
the required $H^1$ estimate follows from the product
rule. The second operation therefore costs $O_u(1)$.
All estimates are uniform in $b$.

The remaining determinant uses just two scalar symbols.
In finite cell dimension the linear corrections in (LIH2)
cancel by taking the trace of the diagonal blocks.
Constant congruences now cancel by ordinary determinants.
The mean logarithm of each $\phi_{\pm v}$ is zero by
oddness of the jump logarithm and the log-sine integral.
Thus it remains to add the two ordinary scalar Toeplitz
log determinants.

## The pure scalar formula at this exponent

Put $\alpha=1/2+iv$, $\beta=1-\alpha$. The determinant
$D_N(\alpha,\beta)$ for $\phi_v$ is
$$
   \prod_{j=1}^N
      \frac{\Gamma(j)\Gamma(j+1)}
           {\Gamma(j+\alpha)\Gamma(j+\beta)} .                  \tag{LIH5}
$$
For completeness extend the symbol to integral shifts
of $\alpha$, keeping the sum one, by
$2\sin(\theta/2)\exp(i(\alpha-1/2)(\theta-\pi))$
on $(0,2\pi)$. Its mean is
$\sin(\pi\alpha)/(\pi\alpha(1-\alpha))$, by integrating
the two exponentials. This proves the first factor by
reflection. Shifting $\alpha$ up or down multiplies the
symbol by $-e^{\pm i\theta}$. The corner minor identity
for a determinant therefore gives
$$
 D_N D_{N-2}=D_{N-1}^2-
     D_{N-1}(\alpha+1,\beta-1)D_{N-1}(\alpha-1,\beta+1).
$$
For the product in (LIH5) the shifted product divided
by $D_{N-1}^2$ is
$\alpha\beta/((N-1+\alpha)(N-1+\beta))$ by cancellation,
giving exactly this identity. No gamma pole occurs at
any of the integral shifts. Induction from $D_0=1$
proves (LIH5). By Stirling expansion the log of the
$j$th factor at the original parameters is
$\alpha\beta/j+O_v(j^{-2})$. Each symbol thus contributes
$(1/4+v^2)\log N+O_v(1)$. This proves (LIH1).

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
