# Long occupied intervals and a boundary operator

**[Proved.]** Take the occupied Gaussian component of
[the qubit interval state](FLUCT_STATE.md) at $t=0$, with $h,A,p>0$.
Put $m=\sqrt{2A/h}$, $L=ml$, and let the scaled interval length
$l$ grow **after** taking the fluctuation limit. The conditional
state $\sigma$ in (FQ1) has symplectic eigenvalues $\nu_j\ge1$
in vacuum units, including repetitions. Uniformly for $L\ge2$,
$$
 \sum_j \sqrt{1-\nu_j^{-2}}\le C\log L .                        \tag{LIB1}
$$
In particular a logarithmic determinant at a parameter $0\le u<1$
can be integrated up to $u=1$ in computing the entropy coefficient.
The estimate allows a mode at exact singular value one in
the auxiliary problem, removed by conditioning. It does not
assume a mass regularization of the physical number phase.

## The operators

Dilate the interval to $I=(0,L)$, and denote restriction of a
line multiplier $a$ by $W(a)$, extending functions by zero.
Use $D$ for the full-line Fourier multiplier
$$
 s(q)=|q|/\sqrt{1+q^2}.
$$
Let $H=W(s)$, let $e=L^{-1/2}1_I$, and write $P_0$ for
orthogonal projection off $e$ and $\mathcal K=e^\perp$.
By [(FW1)](FLUCT_WEYL.md) and the conditional covariance (FQ1)
the two real covariances on $\mathcal K$ are
$$
 H_c=(P_0 H^{-1}P_0|_{\mathcal K})^{-1},\qquad
 B=P_0 W(1/s)P_0|_{\mathcal K}.                                  \tag{LIB2}
$$
The first formula is the Schur complement in the constant
direction. The second uses only the form on mean-zero tests.
Also $V=(p/m)L\langle e,H e\rangle$ in (FE1).

At each fixed $L$, $I-H$ is positive trace class by integration
of plane-wave projections against $1-s\in L^1$. The compression
has no kernel for $H$ since $s>0$ almost everywhere, so $H$
is boundedly invertible. Likewise $B-I$ is positive trace
class on $\mathcal K$. In the plane-wave integral with
$1/s-1$, the squared norm after projection is $O_L(q^2)$
near zero. These facts justify all inverses in (LIB2).
In particular $H_c-I$ is trace class. Set
$M=H_c^{1/2}B H_c^{1/2}$.

## Across both cuts

The complement is $J=\mathbb R\setminus I$. Use the blocks
of $D$ on the two sets, with $D_{II}=H$. There is a contraction
$C$ from the exterior to the interior with
$$
 D_{IJ}=H^{1/2} C D_{JJ}^{1/2}.
$$
Indeed positivity bounds the mixed form by the geometric
mean of the two energies, and both ranges are dense.
We prove $\|C\|_1\le C_0\log L$ in trace norm.

In position coordinates $D$ is identity minus convolution
by the probability kernel
$$
 K(x)=\frac1\pi\int_0^1
              \frac{r e^{-r|x|}}{\sqrt{1-r^2}}\,dr .
$$
Fourier transformation gives $1-s$ by the substitution
$r=\sin\theta$. In particular $K(x)\ge c(1+|x|)^{-2}$
by restricting to $r\le1/(1+|x|)$. The quadratic form
of $D$ is half the integral of squared differences against
$K$. For a function on just one set retain the differences
against its zero extension. Thus the interior and exterior
forms dominate constant multiples of the weights
$$
 w_I(x)=1/(1+\min(x,L-x)),\qquad
 w_J(y)=\frac{L}{(1+d)(1+d+L)},\quad d=\operatorname{dist}(y,I).
                                                                    \tag{LIB3}
$$
Consequently $\|C\|_1$ is bounded by a constant times
$\|w_I^{-1/2}D_{IJ} w_J^{-1/2}\|_1$. To see the factorization
use the bounded maps $D_{JJ}^{1/2} f\mapsto w_J^{1/2} f$ and
$H^{1/2}g\mapsto w_I^{1/2}g$ on the two dense ranges.

For the left exterior half-line insert the Laplace integral
for $K$. The integrand without its scalar weight is rank one.
Its two norms are bounded by
$$
 C_1\min(L,r^{-1}),\qquad
 C_1(r^{-1}+L^{-1/2} r^{-3/2})
$$
by integrating $(1+x)e^{-2rx}$ on the interval and
$(1+d)(1+(1+d)/L)e^{-2rd}$ on the half-line. Their product
integrated with $r/(\pi\sqrt{1-r^2})$ is $O(1)$ below
$1/L$ and $O(\log L)$ above. Reflection handles the other
cut. This proves the trace norm bound.

## The mode removed by conditioning

Minimizing the line energy over exterior extensions gives
$$
 \inf_{v\in L^2(J)}\langle f\oplus v,D(f\oplus v)\rangle
   =\langle H^{1/2}f,(I-CC^*)H^{1/2}f\rangle
$$
by dense range. Its dual quadratic form at $g\in\mathcal K$
is exactly $\langle g,Bg\rangle$. Indeed maximize twice the
real pairing with $g$ minus the energy over both $f,v$.
In Fourier space complete the square, approaching the
supremum by cutting out frequencies near zero. At $e$ the
same supremum is infinite because $1/s$ has a logarithmic
singularity in the integral and the constant has nonzero
mean.

Since $CC^*$ is compact, $I-CC^*$ has a bounded inverse
off its kernel. The dual form is finite on $\mathcal K$,
so the kernel is contained in the span of $H^{1/2}e$,
and divergence at $e$ makes it precisely that span.
The map $H^{-1/2}H_c^{1/2}$ from $\mathcal K$, with
inclusion understood, is unitary onto its orthogonal
complement by (LIB2). Duality now identifies $M$ with
$(I-CC^*)^{-1}$ on that complement. Thus its eigenvalues
$\nu_j^2$ are at least one and (LIB1) follows by deleting
the unit singular value of $C$.

## Entropy and the integral endpoint

For clarity, changing real Weyl tests by $H_c^{-1/2}$ in
the first slot and $H_c^{1/2}$ in the second preserves
the commutation form and gives covariances $I,M$.
Then an orthogonal change diagonalizes $M$ and reciprocal
fourth-root scalings make each pair equal to $\nu_j$.
These operations preserve entropy. An orthogonal change is
second quantized. Each positive reciprocal scaling here
differs from identity by a trace class operator and can
first be diagonalized. In each coordinate the change
by $e^r,e^{-r}$ is a unitary dilation of the oscillator,
with vacuum overlap $(\cosh r)^{-1/2}$ from the Gaussian
integral. The sum of $r^2$ is finite, so finite products
and their inverses converge strongly on the dense vectors
supported in finitely many modes, by the product of tail
overlaps. This gives the required unitaries.

An equal-variance pair $\nu_j$ has the geometric oscillator
state of mean $(\nu_j-1)/2$. For example mix coherent states
with circular Gaussian amplitude of this variance and
integrate in number coordinates. These means are summable
since $M-I$ is trace class. Factorization of the Weyl
formula identifies the product state, whose count
probabilities live on finite occupations and whose entropy
is the sum of their one-mode entropies. With
$g(x)=(1+x)\log(1+x)-x\log x$ this gives
$$
 \mathcal S(\sigma)=\sum_j g((\nu_j-1)/2)
       =\tfrac12\int_0^1 F_L(u)\,du,\qquad
 F_L(u)=\log\det\left(I+\frac{M-I}{1-u^2}\right).                \tag{LIB4}
$$
The scalar identity follows by differentiating in $\nu>1$
and evaluating at one. Use nonnegativity to sum it.

For $y=1-\nu^{-2}$ the increment of the individual log
determinant from $u=0$ is $\log(1+y u^2/(1-u^2))$.
Since $\log(1+x)\le2\sqrt x$, (LIB1) gives
$$
   0\le F_L(u)-F_L(0)\le C_2\log L/\sqrt{1-u^2}.                  \tag{LIB5}
$$
This is an integrable bound on the normalized increment,
uniform over the large lengths. It will suffice to compute
the log determinants for each **fixed** $u<1$.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
