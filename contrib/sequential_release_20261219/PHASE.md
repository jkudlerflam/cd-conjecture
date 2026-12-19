# A phase or a surcharge instead of a discount

**[Proved, additional weak-read limit.]** Use the
[sequential model](README.md) with the same even $n$,
assumptions on tapes and record, and positive $\Delta$.
First take the fourth-order release coefficient on a
fixed ring. Subtract scalars and divide by $t^4$, then
take $t\downarrow0$. Each option below gives a symmetric
nonsingular link in this limit, hence the same infinite
free count $c_L=c_R=n/2$. Definiteness and persistence at
small fixed $t$ are separate questions in these cases.

## Additive energies with a relative phase

Set $\delta=0$. Multiply the right-leg creation by
$\exp(i\phi)$ when the left head from the same junction
is already out, conjugating on annihilation. Take any
fixed $\phi$ outside $2\pi\mathbb Z$ and sufficiently
small positive $\Delta$ at each fixed $n$. In (1) this
replaces the squared numerator by
$|1/x+\exp(i\phi)/y|^2$. It changes the scalar kernel by
$$
          -\frac{\chi}{xy(x+y)},\qquad
                   \chi=2(1-\cos\phi)>0.
$$
No neutral intermediate or distinct-junction process
acquires the phase. The edge heat calculation is
unchanged.

Write $a=\int f(s)\,ds,\ b=\int s f(s)\,ds$ with the
[limiting common profile](README.md#rank-at-additive-and-discounted-prices),
and put $g(s)=\int_s^\infty f(u)\,du$. The limiting
transfer in units of $4t^4$ becomes
$$
       -\chi\int_0^\infty g(s)g(s)^t\,ds
                +a b^t+b a^t+(2/\Delta) a a^t .
$$
The integral is positive definite by differentiating
once. The expression is strictly negative on $a^\perp$.
Since $a\ne0$ by the edge formula at zero Laplace shift,
small enough $\Delta$ gives a positive direction. The
inertia is exactly one positive and $n-1$ negative.

## A small positive joint surcharge

Keep the original real releases. For any fixed $\Delta>0$
and all sufficiently small positive $\delta$ the limiting
transfer is
$$
 \delta^2 G_\delta+
 [a,b]\begin{pmatrix}2/\Delta&1\\1&-\delta\end{pmatrix}[a,b]^t ,
$$
where $G_\delta$ is the positive definite Gram of the
twice integrated limiting profiles with weight
$e^{-\delta s}$. It is continuous through $\delta=0$.

Here $a,b$ are independent. Indeed $a=\widehat f(0)$
and $b=-\widehat f'(0)$. For the chosen endpoint costs
$1,0$ the [explicit transforms](../edge_readout_20261219/README.md#rank-for-both-coupling-limits)
give, writing $x=s+4$ and $U_0=1,U_1=x$,
$U_{j+1}=xU_j-U_{j-1}$,
$$
 \frac{\widehat f_n(s)-\widehat f_1(s)}
      {\widehat f_1(s)}
     =\frac{2U_{n-2}}{U_{n+1}+U_n+2U_{n-1}}.
$$
This has strictly negative derivative at $s=0$. Each
successive ratio $U_j/U_{j-1}$ is positive with positive
derivative there by the recursion, and dividing by
$U_{n-2}$ expresses the denominator in such products.

At zero surcharge the restriction to the span of $a,b$
is nonsingular with one eigenvalue of each sign. The
coupling to its orthogonal complement is $O(\delta^2)$.
The Schur complement there is $\delta^2$ times the
positive compression of $G_\delta$ plus $O(\delta^4)$,
so the full inertia is $n-1$ positive and one negative
for small positive surcharge.

In both versions, for a symmetric link a common orthogonal
change of the active Majoranas within each cell gives
independent sine dispersions. Each nonzero eigenvalue
contributes one slope of each sign regardless of its
sign. The spectator gap remains. The [operator check](check.py)
covers both kernel identities on small walks.

Codex GPT-6, 2026-12-19. No independent review.
