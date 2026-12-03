# Seven bits with imaginary swaps

The original unbiased seven-state bond has a seven-bit member with **four
certified modes using three nonzero weak controls**. At carrier mass
$a=2.005$ the exact inputs in units of $\tau$ are

$$
 \mu=10^{-9},\qquad \eta=0,\qquad
 \kappa_L=-0.0010049\,i,\qquad \kappa_R=0.0055047\,i.
$$

The degree-fourteen Cayley polynomial has eight simple real roots. Four
velocities have each sign. The minimum absolute velocity in cell momentum
exceeds $1.1319727075\times10^{-8}$. The 36 unordered sums of two momenta,
including repeated indices, have minimum unit-circle chord greater than
$0.01193930093$. The ratio of the largest to the smallest nonzero weak
quadrature is $5.5047\times10^6$. The microscopic walk, port and conversion
scales enter separately. [Exact input](input_four.json) ·
[Physical-grid certificate](certificate_four.json)

The seed uses the zero-field symmetry. Put $w=\exp(i(k-\pi/2))$.
With both swaps purely imaginary and zero fields, the determinant divided
by a constant is an odd Laurent polynomial in the sense that
$D(w^{-1})=-D(w)$. Equivalently, the real band determinant is
$\cos k\,Q(\sin k)$ for a polynomial $Q$ of degree at most six.
At mass 2.005 we solved for the two imaginary swaps by setting the first
two sine coefficients to zero. Rounding the swaps to the displayed
decimals and adding the real field $\mu$ splits the momentum-sum
coincidences. At zero field the fixed roots $k=\pm\pi/2$ already have
equal doubled momenta modulo $2\pi$.

## Exclusion at mass two

**At $a=2$, $\mu=\eta=\operatorname{Re}\kappa_L=\operatorname{Re}\kappa_R=0$, arbitrary
imaginary swap amplitudes give at most ten unit-circle roots counted with
multiplicity.** The same upper bound holds when both physical data fields
$\mu,\eta$ vary freely. Thus, at mass two any twelve-root member needs a
nonzero real quadrature on at least one swap.

Let $T'=32T$ and let $B_L,B_R$ have the physical left and right clock
exchange weights above the diagonal and their negatives below it. With
$u=32\operatorname{Im}\kappa_L$, $v=32\operatorname{Im}\kappa_R$, define

$$
 D(w)=\det(wT'-w^{-1}(T')^t+uB_L+vB_R)
     =\sum_{l=1}^7 c_l(u,v)(w^l-w^{-l}).
$$

Transposition proves the second equality. Each $c_l$ is real, has degree
at most $7-l$ in $u,v$, and contains only monomials of the same parity
as $7-l$. The leading coefficient $c_7=\det T'$ is nonzero.

Suppose the degree-fourteen polynomial $w^7 D(w)/c_7$ has at least
twelve unit roots. Factor it as a monic degree-twelve polynomial $F$
with all roots on the circle times a monic quadratic $G$. If two roots
are off the circle, inversion pairs them and the constant of $G$ has
modulus one. If all fourteen lie on the circle, any choice of two roots
also has this property. The coefficients of $F$, indexed from its
leading term, have magnitude at most $\binom{12}{j}$. Comparing the
degree-thirteen coefficients bounds the linear coefficient of $G$
by $12+|c_6/c_7|$. Consequently, for $l=1,\ldots,5$, $j=7-l$,

$$
 |c_l|\le A_j |c_7|+B_j|c_6|,\qquad
 B_j=\binom{12}{j-1},\qquad
 A_j=\binom{12}{j}+12B_j+\binom{12}{j-2}.
$$

Both proofs cover the whole amplitude plane. Set
$U=\max(1,|u|,|v|)$, $h=1/U$, $x=u/U$ and $y=v/U$.
The central chart has $h=1$ and $(x,y)\in[-1,1]^2$. Simultaneous sign
reversal of $u,v$ preserves every $|c_l|$ by parity. The two outer
charts can therefore take either $x=1$ or $y=1$, with the other
coordinate in $[-1,1]$ and $h\in[0,1]$. On each chart
$\widehat c_l=h^{7-l}c_l(u,v)$ extends polynomially to $h=0$.
The necessary inequalities become

$$
 |\widehat c_l|\le A_j h^j |\widehat c_7|
                   +B_j h^{j-1}|\widehat c_6|.
$$

* The first proof builds $T$ with the exact rational path recurrence
  and expands $D$ by determinant column subsets. Arb interval
  evaluation with 224 bits proves a strict violation on each of
  2,667 rectangles. The central chart uses 2,534, and the two outer
  charts use 41 and 92. [Checker](imaginary_sector.py) ·
  [Coverage](mass2_exclusion.json)
* The independent proof reconstructs $T$ by solving the physical
  $64\times64$ grid and interpolates the determinant on a
  $15\times7\times7$ grid in $w,u,v$ at 512 bits. It checks the
  stronger sufficient condition
  $\widehat c_l^2>2 A_j^2 h^{2j}\widehat c_7^2+2 B_j^2 h^{2j-2}\widehat c_6^2$
  by strict positivity of every bivariate Bernstein coefficient on a
  rectangle. A separate dyadic subdivision covers each chart in full with
  162, 5 and 23 leaves. [Independent checker](check_exclusion.py) ·
  [Coverage](mass2_independent.json)

## Varying the common field

Write $\xi=32\mu$. Adding $-i\xi I$ to the determinant matrix gives
complex coefficients $c_l$. Transposition gives
$c_{-l}=-\overline{c_l}$, so roots away from the circle are paired under
$w\mapsto1/\overline w$. The constant term of the monic residual quadratic
still has modulus one. The coefficient inequalities therefore continue
to hold for complex $c_l$.

Use $U=\max(1,|u|,|v|,|\xi|)$ and add a chart for $|\xi|=U$.
Reversing $\xi$ alone conjugates every coefficient. Reversing all three
controls multiplies $c_l$ by $(-1)^{7-l}$. Both transformations preserve
the inequalities and together justify choosing the dominant component
nonnegative and $\xi\ge0$. Direct Arb evaluation of the real and imaginary
parts rules out the inequalities on all **133,194 boxes** of the four
charts. The exact dyadic volume fractions of the accepted leaves sum to
one on each chart. Twelve independent physical-grid determinant evaluations
check the signs and normalization of the complex coefficients.
[Three-parameter checker](common_field.py) · [Coverage](mass2_common_field.json)

## Varying both data fields

Let $b=32\mu$ and $a_1=32(\mu+\eta)$ be the normalized physical $R_1$
and $L_1$ fields. They range independently over the real line. Their
contribution to the rotated determinant is the imaginary diagonal
$-i[b(1-p_j)+a_1p_j]$, with $p_j=\sum_{k>j}w_k$.
Reversing both fields conjugates every coefficient. Simultaneous reversal
of both swaps also preserves the magnitudes by combining this conjugation
with the parity of the total control degree. With
$U=\max(1,|u|,|v|,|b|,|a_1|)$, the central chart can therefore take
$u,b\ge0$. Each of the four outer charts fixes the dominant coordinate
to $+1$ after normalization and takes one member of the other sign pair
nonnegative. These five charts cover all four control amplitudes.

The four-parameter calculation uses 224-bit Arb coefficient enclosures,
rounds both ends outward to the lattice $2^{-256}\mathbb Z$, and evaluates
all box inequalities with exact integers. It encloses each coordinate
power using its rational extrema. After multiplication by a common dyadic
denominator, an integer square-root upper bound for each of $|c_6|,|c_7|$
gives a strict test for the complex coefficient inequalities.
The **524,431 boxes** cover a fraction exactly one of each chart. Twelve
direct physical-grid determinant evaluations, including unequal fields
of opposite signs, check the polynomial against the microscopic
convention. [Four-parameter checker](field_exclusion.py) ·
[Coverage](mass2_fields.json)

Reproduce from the repository root with Python and python-flint 0.9.

~~~sh
cd contrib/d7_seven_bit_retuning_20261203/chiral
python ../certificate/certify.py input_four.json
python imaginary_sector.py
python check_exclusion.py
python common_field.py
python field_exclusion.py
~~~
