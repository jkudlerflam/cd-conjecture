# Finite quadratic response at definite crossings

**[Proved.]** In the [crossover notation](CROSSOVER.md)
assume that each velocity compression $D_q$ is positive
or negative definite, with either sign allowed at different
$q$. Coincidences and arbitrary unequal speeds are allowed.
Take the [even family](SECOND.md) or, at $d_*>16$, the
[arbitrary family](ODD_SECOND.md). Write $\sigma=1/5$
in the former case and use the stated $\sigma$ in the
latter. Let $a$ be the sea expectation of $V$ per cell.
Let $v_i$ be the signed original velocities, and put
$$
 L(a,b) =
 \begin{cases}
 (\log a-\log b)/(a-b),&a\ne b,\\
 1/a,&a=b,
 \end{cases}\qquad a,b>0 .
$$

1. Throughout $|t|^{1+\sigma/2}\ll T\ll1$, including
   $T$ comparable to $|t|$, the free-energy drop has the
   **same** coefficient as the unperturbed chain,
   $\pi\sum_i |v_i|^{-1}/24$ multiplying $T^2$. The
   entropy densities have twice that coefficient times
   $T$. The interval result reduces to
   $(d_*/12+o(1))\log\ell$ throughout (26) with the
   applicable exponent.
2. The thermodynamic ground density, when defined, is
   $$
      e_K=e_X+t a + t^2(B_2-Q(m))+O(|t|^{2+\sigma}),
                                                               \tag{31}
   $$
   with $B_2$ from the corresponding theorem. The
   additional nonnegative quadratic form is
   $$
   \begin{aligned}
   Q(m)={}&{1\over4\pi}\int_0^{2\pi}
      \sum_{\lambda_i(k)<0<\lambda_j(k)}
       { |m_{ij}(k)|^2\over \lambda_j(k)-\lambda_i(k)}\,dk\\
     &+{1\over8\pi}\sum_q\sum_{i,j\ {\rm at}\ q}
         |(M_q)_{ij}|^2 L(|v_i|,|v_j|).
   \end{aligned}                                                \tag{32}
   $$
   The first line uses an eigenframe of $h(k)$, the
   second an eigenframe of $D_q$. The second line includes
   diagonal entries. It can be nonzero even when the
   first line vanishes.

For a linear family in finitely many bond directions this
is a second-order Taylor expansion at the origin. The
error is uniform on the unit sphere of directions.
With $Z=0$, $-B_2$ is a nonnegative quadratic form by the
vacuum formulas, or by the limit of the quadratic
commutators (30). Thus $Q-B_2$ is a finite positive
semidefinite response tensor. Ground-state directional
slopes have the derivatives of the Taylor polynomial to
$O(|t|^{1+\sigma/2})$ by taking two secants of step
$|t|^{1+\sigma/2}$, including at a possible nonsmooth
point of the perturbed problem.

## The trace per energy is constant

Reverse $x$ at negative definite crossings so $D>0$.
Each ordered eigenvalue of $xD+M$ increases strictly.
The multiset of positions at which these branches take
the value $y$ is the spectrum of
$D^{-1/2}(y I-M)D^{-1/2}$. Its sum has derivative
$\operatorname{tr}D^{-1}$. Thus for integrable test
functions
$$
        \int_{\mathbb R}\operatorname{tr} f(xD+M)\,dx
                   =\operatorname{tr}(D^{-1})\int f(y)\,dy .
$$
First take interval indicators by subtracting the two
position sums. This proves the assertion for general
functions by integration. At energy zero all roots
are real, with total multiplicity the dimension of $D$,
and transverse. The sum of their inverse slopes is
$\operatorname{tr}D^{-1}$ by the same identity at zero.
This proves the first part from (21), (22) and (26),
taking subsequences of $t/T$ if necessary.

## The sea shift at the crossing itself

Write $f(y)=\min(y,0)$ and
$$
 I(M)=\int_{\mathbb R}
     \operatorname{tr}[f(xD+M)-f(xD)-{\bf1}_{x<0}M]\,dx .
$$
This integral has bounded support. Replace $f$ in both
terms by its convolution $f_0$ with a symmetric smooth
compactly supported probability density. The replacement
is exact by the trace identity applied to $f_0-f$.
The resulting integral is smooth in $M$ near zero since
one fixed bounded interval suffices there. Its first
derivative at zero vanishes by symmetry. Moreover
$I(bM)=b^2 I(M)$ for $b>0$ by the original formula.
It is therefore exactly its quadratic Taylor term.

In the eigenframe of $D$ with positive eigenvalues $a_i$,
the second derivative in direction $M$ has coefficients
of $|M_{ij}|^2$ equal to
$$
       \int_{\mathbb R}
         {f_0'(a_i x)-f_0'(a_j x)\over(a_i-a_j)x}\,dx
                          =-L(a_i,a_j).
$$
The divided difference follows by differentiating the
trace once to obtain $f_0'$ and differentiating this
matrix function in an eigenbasis. One can first do so
for polynomials by the product rule and then approximate
in two derivatives on the fixed bounded range. For the
integral differentiate the numerator divided by $x$
with respect to $a_i$, obtaining $-1/a_i$ after
integration, since $\int f_0''=-1$. This also gives
the coincident limit. Consequently
$I(M)=-\tfrac12\sum_{i,j}|M_{ij}|^2 L(a_i,a_j)$.
## Combining with the regular integral

In the integral for the $Y$ sea, remove the arcs
$|k-q|\le C|t|$ at a sufficiently large fixed $C$.
On the remainder the ordinary second-order expansion
of [the response proof](RESPONSE.md#proof) has a
uniform cubic error. Indeed near a definite zero the
entire soft cluster has one sign on each retained side
throughout the interpolation. The distance to the
opposite-sign cluster is bounded below by a fixed gap,
so the contour for differentiating the sum can pass
through this gap even when a soft energy approaches zero.
This also bounds the integrand in the first line of (32).
Extending that line across the removed arcs therefore
costs $O(|t|^3)$ after multiplication by $t^2$.

On the arcs subtract the value and the linear response
at $t=0$. Gapped contributions cost $O(t^2)$ per momentum.
In a smooth cluster frame replace the soft matrix by
$xD_q+t M_q$, the unperturbed one by $xD_q$ and the
linear variation by $t M_q$. The combined error is
$O(t^2)$ pointwise by the cluster expansion and
definiteness at $t=0$ on either side. After integration
the remaining term is exactly $I(t M_q)$, with velocity
sign reversed in the negative definite case by changing
the integration variable. Restoring the factor $1/(4\pi)$
of the Majorana vacuum gives the second line of (32).
The resulting $e_Y$ expansion and the second-order spin
comparison prove (31).

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
Run `python3 definite.py` here with NumPy and SciPy,
about two seconds. The [check](definite.py) integrates
the subtracted trace directly for five Hermitian pencils
with fixed seeds, including repeated and close velocities,
and compares the root-position sum. See [output](definite.txt).
