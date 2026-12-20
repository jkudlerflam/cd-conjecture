# Entropy gained by doubling a physical qubit interval

**[Proved in ordered limits.]** Under the hypotheses and notation of
[the actual entropy difference theorem](FLUCT_DIFFERENCE.md), for
each fixed $r>0$,
$$
 \lim_{l\to\infty}\lim_{\lambda\downarrow0}
     [S_\lambda(rl)-S_\lambda(l)]=\frac{a_*}{3}\log r .
$$
Here $a_*=1$ in strict occupation and is the limiting occupied
probability in the coexistence version. This includes zero tilt
and zero temperature. The thermodynamic limit comes first.
The previous leading logarithm alone would allow bounded
oscillations that could spoil this conclusion.

## Retaining the boundary factor

Use [the determinant reduction](FLUCT_DET.md) with $L=ml$.
Write $w=e^{x-L}$ on $(0,L)$, $r_L=\langle w,R^{-1}w\rangle$,
$A_L(u)=\langle 0\oplus w,W(G)^{-1}(0\oplus w)\rangle$.
Direct integration of the exponential kernel gives
$R^{-1}w=2(x+1)/(L+2)$ and $r_L=2L/(L+2)$.
Put $b_u=1-u^2$. Since
$R-u^2Y^*Y=b_u R+u^2|w\rangle\langle w|/2$, the inverse
pairing for $G_0$ is $A_L^0=r_L/(b_u+u^2r_L/2)$ and
$$
 \mathcal E_L(G_0)=\log(1+L/2)+\log(1+u^2r_L/(2b_u)).
$$
The omitted term on the right of (LID5) is exactly
$-\log(A_L/A_L^0)$ by the restriction formula there.
Using $mV/p=L\langle e,H e\rangle$ and $L/(1+L/2)=r_L$
therefore yields
$$
 \log(mV/p)+F_L(u)=\mathcal E_L(G)+\log(b_u A_L(u)).
$$

Translate to $(-L,0)$ so the test function is the restriction
of $e^x$. The variational formula for the inverse pairing is
the supremum of twice the real linear pairing minus the
quadratic form. Extending trial functions by zero shows that
$A_L$ increases with $L$. For $L\ge2$, it lies between a
positive constant and $r_L/(1-u)$ by the norm and diagonal
bounds in the reduction. Thus its limit $A_\infty$ exists
for each $u<1$, and the log correction is dominated in
absolute value by $C+|\log(1-u)|$.

## Integrated constant

By [(LE6)](FLUCT_CONSTANT.md) and the integral with measure
$du/2$ in [the leading logarithm](FLUCT_LONG.md), dominated
convergence now gives
$$
 D(l)=\tfrac12\log V_l+\mathcal S(\sigma_l)
     =\tfrac13\log(ml)+\tfrac12\log(p/m)+C_*+o(1),\qquad
 C_*=\tfrac12\int_0^1 [K(u)+\log(b_u A_\infty(u))]\,du .
$$
The count variance asymptotics in the same calculation give
$\mathcal S(\sigma_l)=\tfrac13\log L-\tfrac12\log\log L+
C_*-\tfrac12\log(2/\pi)+o(1)$. Taking the physical
difference at fixed lengths first gives $a_*[D(rl)-D(l)]$,
proving the claim. No simultaneous limit or fixed-coupling
CFT identification follows.

There is also a one-site consequence. Write $T_\lambda(n)$
for entropy on $n$ sites and $n=\lfloor lZ/\lambda\rfloor$.
Both the inner lower and upper limits of
$n[T_\lambda(n+1)-T_\lambda(n)]$ tend to $a_*/3$ as
$l\to\infty$. Indeed strong subadditivity and translation
invariance give concavity in $n$. Bound the increment by
the forward and backward secants to lengths $rl$ and $l/r$
with the same rounding, $r>1$. After the two limits these
give bounds $a_*\log r/[3(r-1)]$ and
$a_*\log r/[3(1-1/r)]$ respectively. Let $r\downarrow1$.

Codex GPT-6, 2026-12-20. Analytic proof. No independent review.
