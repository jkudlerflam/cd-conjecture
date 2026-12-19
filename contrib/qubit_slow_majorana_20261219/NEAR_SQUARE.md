# A near-quadratic logarithmic window for qubit fields

**[Proved.]** For the physical nearest-neighbour qubit line
$$
 H=\sum_j[X_jY_{j+1}+((2/\pi)g+h)Y_jX_{j+1}+gZ_jZ_{j+1}]
$$
in any invariant thermodynamic ground representation let
$p=|g|\to0$, $\lambda=\log(1/p)$, $L=1+\log\lambda$ and
$\gamma=p^2\lambda$. Uniformly for real detuning $h$,
$$
           \Delta_{\rm spin}\le C(p^2 L/\lambda+|h|).          \tag{163}
$$
This is an upper bound to the **positive** spectrum,
also in the even spin sector. The multi-time packet
limit, dispersion and positive spectral weight of
[(101)–(103)](CONTINUUM.md) hold throughout
$$
             1\ll R\ll\lambda^2/L,\qquad hR/\gamma\to m.        \tag{164}
$$
For example the even spectrum has weight in each
fixed open interval above $8|m|$ in units $\gamma/R$.
The coupling varies in these statements. A fixed
coupling infrared theorem is still missing.

## Quantitative overlap with extra factors

For now let $\lambda\le R\le\lambda^2$,
$|h|\le C p^2$. Use bounded-length words in linear
slow packets of bounded Euclidean norm supported
within $\lambda^5/2$ of zero, with
$\|Df\|_2\le C/R$ on each factor, for $D$ in (98).
In the $u$ gauge all stride-two differences have
Euclidean norm $O(1/R)$. Set $b=L/\lambda$,
$P_b={\bf1}_{[0,b\gamma]}(G)$. For $C_f$ in (128)
with $f$ also satisfying these bounds we have
$$
       \|P_b Z_1 C_f Z_2\psi_\sigma\|
                       \le C(L/\lambda+R^{-1/2}).               \tag{165}
$$
With $Z_2=I$ this is [(161)](PRIMITIVE.md), since
$|\tau|\le C/\lambda$. For the other factors use
(90) and the [graded overlap identity](OVERLAP.md#moving-the-remaining-factors)
up to offset $l\le\lambda$. The norm of the omitted
tail is $O(1/\lambda)$ by (150). For each
anticommutator, the parity replacement of the
coefficients costs $O(l/R)$, thus $O(L/R)$ after
summation. The resulting sums have form
$$
       V=\sum_j w_j V_{j,r},\qquad
       \|w\|_1\le C,\quad\|w\|_2\le C/\sqrt R .
$$
Indeed each factor in $w_j=c_j b_{j+r}$ has
supremum $O(1/\sqrt R)$ by telescoping its squared
moduli in steps of two. The same bounds show that
$V$ passes the remaining linear factors at cost
$O(1/\sqrt R)$ in norm. We bound its action on
$\psi_\sigma$.

Replace that vector by $F_\sigma\Omega$ at cost
$O(L/\lambda)$ by (154) and the sign bound preceding
it. We can evaluate the squared norm on the measured
ring of $N\sim\lambda^8$ sites, averaged over even
translations, up to the outcome probability and
$O(\lambda^{-3}+N/M)$ by the [one-sign comparison](BALANCED.md#the-remainder-on-the-measured-sign).
Here the whole diameter is $O(\lambda^5)$, and
$\|V\|$ is bounded. In the detuned vacuum of that
outcome the scalar Wick part is $O(L/\lambda)$ by
(127), since it vanishes in the massless vacuum
by the opposite-offset identity in the overlap proof.
This also follows directly on the ring from the
imaginary antisymmetric contractions.

Each remaining term in $V$ is a weighted normal
quadratic with two projected shifted site fields.
The terms with at least one annihilator have norm
on the measured state $O(\sqrt{d_N})$ by (110)
in that vacuum and the absolute sum of weights.
For the pure creation term $T$, its adjoint has
this same bound on the state. The vacuum norm of
$T$ is at most $C\|w\|_2$ by orthogonality in the
two-index tensor before projection. In
$[T^*,T]$ the four-field terms cancel. The scalar
is the squared vacuum norm, and each other term
has a cross contraction times a normal one-creator,
one-annihilator expectation of magnitude at most
$C d_N$ by the annihilation bounds at both ends.
Summing absolutely in the two weights gives
$\varphi(T^*T)\le C(\|w\|_2^2+d_N)$ for the measured
outcome. This proves $\|V\psi_\sigma\|\le
C(R^{-1/2}+L/\lambda)$ by (154). The offset sum
is absolutely bounded, proving (165).

## The projected generator

Write $\mathcal L_\sigma$ for the derivation in
[(118)](RATE.md#generator-and-positive-spectrum).
For the above words,
$$
 \begin{split}
 \|(I-P_b)W\psi_\sigma\|&\le C/L,\\
 \|GP_b W\psi_\sigma-P_b(\mathcal L_\sigma W)\psi_\sigma\|
                         &\le C p^2(L/\lambda+R^{-1/2}) .
 \end{split}                                                    \tag{166}
$$
Indeed the estimate before narrowing the projection
in [(141)](FOUR_THIRDS.md) gives
$\|GP W\psi_\sigma\|\le Cp^2$. Divide by
$b\gamma=p^2 L$ and add the negligible tail outside
$P$. For the second line use the product rule in
(99)–(100). The derivative errors there cost
$O(p^2 L/\lambda)$ since $R\ge\lambda$. Replacing
the common sign by its limiting value costs the
same by (153)–(154) and $|d_*(\tau)-2/\pi|\le C|\tau|$.
The incoming generator costs $O(p^2/\lambda)$.
For the cubic apply (165). This proves (166).

Use the earlier continuum proof for $R\le\lambda$.
Otherwise divide the error in (166) by $\gamma/R$.
It is $O(RL/\lambda^2+\sqrt R/\lambda)=o(1)$ in
(164). This holds also for continuum-evolved
smooth tests on bounded time sets. With the first
line of (166), the propagation argument (102) and
the positive-energy identification there prove
(164) in full.

## Gap test

It remains to prove (163) when $h=o(p^2)$, since
[(71)](GAP.md) handles subsequences on which
$|h|/p^2$ is bounded below. Put $a_p=p^2 L/\lambda$,
$R=\kappa\gamma/(a_p+|h|)$ with $\kappa>0$ fixed.
Then $R/\lambda\to\infty$, $R\le\kappa\lambda^2/L$.
Use the two even vectors of [(97)](GENERATOR.md#positive-spectral-weight-below-the-quadratic-scale)
with bump lengths $R,M_0 R$, $M_0>2$ fixed and
the present $P_b$. Their norms tend to $1/\sqrt2$
by (166). In units $\gamma/R$ the generator error
is at most $C(\kappa+\sqrt{\kappa/L})$ and the
detuning costs at most $C\kappa$. The constants
are independent of $\kappa$ since the derivative
bounds are scaled by the actual bump length.
For the shorter packet $R\|Df\|_2$ tends to a
positive bump constant, and for the longer one
it tends to $1/M_0$ times that constant. Hence for
sufficiently small fixed $\kappa$ the two generator
norms are at most $C\gamma/R$ and the off-diagonal
element has modulus at least $c\gamma/R$ by the
same triangle inequality as in (97). Apply (72).
This gives (163), including exact ground degeneracies.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
