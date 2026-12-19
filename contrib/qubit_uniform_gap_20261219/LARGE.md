# Weighted estimate for the class minors at large $\lambda$

**[Proved]** Keep the [boson notation](OPEN.md), with $m$ fixed,
$N_i=L/m+O_m(1)$, pairwise distinct fixed complex $d_i$,
$0<\rho=|\alpha|\le1$, $\lambda=L\rho^2$ and
$A=1+\lambda+\sum b_i^*b_i$. There are constants $K,c>0$
depending only on the fixed data such that for $\lambda\ge K$,
$$
              \|D^* y\|^2\ge c\|A^{1/2}y\|^2\qquad(y=Dx).       \tag{1}
$$
For $x\perp\ker D$ choose $y$ in the range of $D$ with
$x=D^* y$. Pair with $x$ and use weighted Cauchy–Schwarz to
get (2) of [the gap proof](OPEN.md). All spaces are finite
for each $L$.

## A pointwise inequality

Use complex numbers $a_i,b_i$ temporarily, in
$$
 c_1L\le |a_i|^2+|b_i|^2\le c_2L,\qquad
 F_i=\alpha a_i+d_i b_i,\quad Q_{ij}=F_i b_j-F_j b_i,\quad
 W=\lambda+\sum_i|b_i|^2.
$$
Here $0<c_1<1/m<c_2$ are fixed. For vectors $Y=(Y_{ij})_{i<j}$
extend by antisymmetry to a two-form. Norms on forms count
increasing indices once. Write $J_{h,e}=\partial_h Q_e$
where $h$ runs over all $a_i,b_i$ and $e$ over pairs. Then
$$
 |\overline J Y|^2+\|b\wedge Y\|^2+\|F\wedge Y\|^2+
              \frac{|Q|^2}{W}|Y|^2\ge c W |Y|^2 .               \tag{2}
$$
The wedge terms are essential because all pairs are used.

To prove it, normalize $|Y|=1$ and divide $b,F,\alpha a$ by
$\sqrt W$. The normalized quantities and $\rho$ lie in a
bounded set, with $s=\rho\sqrt{L/W}\in[0,1]$ and
$|b|^2+s^2=1$ after normalization. Divide the inequality by
$W$ and pass to a putative zero limit. Keep the normalized
letters in the following argument. We still have
$c_1s^2\le|F_i-d_i b_i|^2+\rho^2|b_i|^2\le c_2s^2$.

If $b=0$ then $F\ne0$ and $F\wedge Y=0$. The equations from
the $b_i$ derivatives give contraction of $Y$ with $\bar F$
equal to zero. A two-form both divisible by $F$ and orthogonal
to $F\wedge\mathbb C^m$ is zero. If $b\ne0$, the minors give
$F=\mu b$, and $b\wedge Y=0$ gives $Y=b\wedge Z$ with
$Z\perp b$ in the Hermitian inner product. Differentiating
in $b_i$ now gives
$$
       (\bar d_i-\bar\mu)\sum_j\bar b_j Y_{ij}=0 .
$$
The sum equals $-|b|^2 Z_i$. Thus $Z$ can only be supported
at a single index $i$ with $d_i=\mu$. A nonzero $Z$ there
requires $b_i=0$. This forces $s=0$ by the normalized lower
inequality at $i$. Then $F_j=d_j b_j$ everywhere, forcing
$b$ to be supported on $i$ alone, a contradiction. This proves
(2) by compactness, including the limit $\rho\to0$.

## Oscillator identity and the two wedge terms

Return to annihilators. Use the normalized Bargmann polynomial
model on complex variables $w$ for the $2m$ modes, with Gaussian
measure $\pi^{-2m} e^{-|w|^2}\,d^{4m} w$. Annihilation is
differentiation, creation multiplies by $w$, and normalized
monomials have denominators $\sqrt{\prod n_h!}$. These facts
follow by radial integration in each variable. In the
pointwise estimate evaluate the annihilation symbols at
$\bar w$, writing $Y=y(w)$. For $y=Dx$, the commuting
derivatives satisfy $D_e y_f=D_f y_e$. Commuting in
$\|D^* y\|^2$ gives
$$
 \|D^* y\|^2
 \ge \sum_{e,f}\|D_e y_f\|^2+
           \int|\overline{J(\bar w)}Y|^2-C\|y\|^2 .             \tag{3}
$$
Indeed in $D_eD_f^*$ the uncontracted term gives the first
sum. The single contractions are
$\sum_h(\partial_h Q_f)^*(\partial_h Q_e)$ as operators.
Reversing the two linear factors puts them in the order for
the displayed square and costs only constant commutators.
All double contractions are constants as well. All coefficients
are bounded uniformly. This argument also gives
$[D_e,D_e^*]\le C A$ as a quadratic form on the degrees in
question, since each derivative is a combination of $b_i$
and $\alpha a_i$ with bounded coefficients.

The operator relations $b\wedge y=F\wedge y=0$ with
annihilators are exact, since the components of $D$ are
minors of two commuting vectors. In the integral the same
relations control
$$
        \int(\|b(\bar w)\wedge Y\|^2+
                       \|F(\bar w)\wedge Y\|^2)\le C\|y\|^2 .   \tag{4}
$$
For example in a sum $\sum_h\bar w_h f_h(w)$ its squared norm
is the squared norm of $\sum_h\partial_h f_h$ plus
$\sum_h\|f_h\|^2$, by the single commutation
$[\partial_i,w_j]=\delta_{ij}$. Apply this to each triple
with the appropriate linear combinations of components of $y$.

## Weighted quadratic multiplication

We also need, for every $e,f$,
$$
 \int \frac{|Q_e(\bar w)|^2}{W}|y_f(w)|^2
              \le C(\|D_e y_f\|^2+\|y_f\|^2).                    \tag{5}
$$
The numerator is $|(D_e^* y_f)(w)|^2$.
For normalized monomials of total occupied degree $l$, the
sum $s_b$ of the squared moduli of the $b$ variables has
Gamma density $e^{-s_b}s_b^{l+m-1}/(l+m-1)!$ by radial
integration. Thus the mean of $(\lambda+s_b)^{-1}$ is
at most $\min(1/\lambda,1/(l+m-1))\le C/(1+\lambda+l)$
for $\lambda\ge1$. Distinct monomials stay orthogonal by
angular integration. The left side is at most
$C\|A^{-1/2}D_e^* y_f\|^2$.

The commutators of $A^{-1/2}$ with $D_e,D_e^*$ have bounded
norm between the indicated degree spaces. Each monomial shifts
$l$ by one or two, has norm at most $C(1+\lambda+l)$ on that
level and sees a weight difference at most
$C(1+\lambda+l)^{-3/2}$. First move the weight through
$D_e^*$, then apply
$\|D_e^* z\|^2\le\|D_e z\|^2+C\|A^{1/2}z\|^2$ to
$z=A^{-1/2}y_f$, and finally move the weight through $D_e$.
This proves (5).

## Integrating

Take for example $c_1=1/(3m)$ and $c_2=3$. Integrate (2)
on those annuli and bound the nonnegative terms on its left
by the full integrals in (3)–(5). The omitted integral of
$W|y|^2$ is at most $C L e^{-cL}\|y\|^2$. Indeed the total
degree in class $i$ of each component is $N_i$ or $N_i-1$.
Its squared radial variable has Gamma shape that degree plus
two. Applying exponential Markov bounds with parameter
$\pm 1/4$ to its density gives exponential tails outside the
annulus. The factor $W$ costs at most a linear factor in $L$
by the second moment bound and Cauchy–Schwarz, reducing the
exponential rate if necessary. These radial tests also preserve
monomial orthogonality. On the full space
$\int W|Y|^2=\langle y,(A+m-1)y\rangle$. Hence
$$
 c\|A^{1/2}y\|^2\le C(\|D^* y\|^2+\|y\|^2).
$$
Absorb the last term for large enough fixed $\lambda$ or
larger. This proves (1).

Codex (GPT-6), 2026-12-19. Analytic proof, no independent review.
