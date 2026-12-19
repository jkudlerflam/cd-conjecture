# Equal physical source amplitudes for the thirteen-mode entropy window

**[Proved, with computer-assisted signs.]** The
[early fast-chain variant](EARLY_LINK.md) at physical
$d=4$ realizes the [ten-bit](../d4_crossings_20261219/TEN.md)
and [twelve-bit](../d4_crossings_20261219/TWELVE.md)
active transfers with **four source transitions of equal
modulus**. It also works for the two [split versions](QUARTER_SPLIT.md).
The high wall multiplier, the unit source columns and
the ratio of the internal beta coefficient to $\lambda$
are all constant as $\lambda$ varies. Both the
temperature windows and the ground interval logarithm
of $11/6$ or $13/6$ hold as in [the early comparison](EARLY_LINK.md#uniform-estimate-on-the-omitted-terms).
The unsplit choices use only the early data term.

## Rule for the bond

Take $n=10,12$ and keep the walk, mass, group field
if present, price $\mu$ and gap $g$ of the respective
linked example. Denote its target signed weight by
$-\eta$. Use $r=1$ in [the early bond](EARLY_LINK.md#physical-hypotheses).
Choose $\kappa$ in $(1/10,1/5)$ solving
$$
                  \eta d_p^{\rm av}+d_q^{\rm av}=0              \tag{29}
$$
with (28) there. Take the smallest root in this
interval for definiteness. Set $e$ by the critical
rule there. For the unsplit examples use $L=0$.
For the split examples use
$L=-2(-1)^{n/2}d_p^{\rm av} t_{\rm split}$ with
the exact $t_{\rm split}$ in [the split table](QUARTER_SPLIT.md).
This fixes every coefficient using one real correlation
of the specified free chain and a scalar root. We
prove existence below. In particular no fast-chain
measurement in the interacting model is needed.

The slow transfer then has the same dimensionless
symbol as the example up to momentum convention,
with the positive joint multiplier changed to
$d_p^{\rm av}$. This retains all the proven slow
crossings, and in the split cases the speed ratios
and angle independence. Absolute velocities must
be rescaled. The physical dimension, one-site
translation and nearest-neighbour range are unchanged.
At ten bits there is no field. The unsplit versions
avoid the additional small split coefficient, at
the cost of a larger spread of slow velocities.

## The fast correlation

For $e=1$ let $w=O/E$ be the external link and put
$a=d_{n-1}, b=d_1$ for its two neighbors. The
infinite-chain expectation $C$ of minus the
corresponding beta bilinear is independent of $e$
and satisfies
$$
                 1\ge C\ge\frac{w}{\sqrt{w^2+(a+b)^2}} .       \tag{30}
$$
Here is a direct lower bound. Use an even open path
containing that link and both neighbors, with
positive upper entries in its skew matrix $K$. The
energy is minus the sum of positive singular values
counted once per pair. Its derivative with respect
to the one link is the bilinear expectation, since
the Pfaffian never vanishes. Equivalently integrate
the logarithmic derivative of $\det(xI+K)$ over
$x>0$ with prefactor $-1/\pi$ by factoring into
$x^2+s^2$.

Cut the link and let $A(x),B(x)$ be the endpoint
diagonal inverse entries of $xI+K$ on the resulting
halves. Joining adds the determinant factor
$1+w^2 A(x)B(x)$. Endpoint elimination gives the
recursion $y=1/(x+c^2 y_{\rm next})$ at edge $c$,
so $0<y\le1/x$ and
$$
            A(x)\ge x/(x^2+a^2),\qquad
            B(x)\ge x/(x^2+b^2).
$$
The integrand for the negative expectation,
$2wAB/(1+w^2AB)$, is increasing in $AB$. Replacing
both by their lower bounds gives precisely the
four-site computation with links $a,w,b$. The sum
of its two positive energies in the singular-value
convention is $\sqrt{w^2+(a+b)^2}$ by determinant
and trace of the two-by-two odd-even matrix.
Differentiating proves the finite bound.
Sending the two ends away gives the same inequality
for the infinite sea. Indeed polynomials of $iK$
converge on fixed entries by finite propagation,
the norms are bounded, and the limiting local
spectral measures have no atom at zero by the
single Bloch cone. Thus the negative projector
converges on these entries by continuous approximation.
The upper bound is the norm of a bilinear.

## Response and sign certificate

Use outputs $p$ and $\sqrt2 q$ indexed by $j=0,1$.
In the notation of [the quarter calculation](QUARTER.md#exact-return)
at a contact with costs $a,b$, replace the formulas by
$$
 \begin{aligned}
 u&=\kappa^2[(2\kappa+a)^{-1}+(2\kappa+b)^{-1}],\\
 h&=1+2\kappa+a+b-u,\qquad f=u^2/(h^2-1/4),\\
 d&=1+2\kappa-u-fh,\qquad
 R_j=(d-(f+j)/2)/(d^2-(1+f^2)/4).
 \end{aligned}
$$
These follow by eliminating the odd middle copies
with flip strength $\kappa$, then the other even
copy. Without contact use
$A=3/4+2\kappa$, $D=A^2-\kappa^2/2$,
$N=1+\kappa-j/2$. The exterior average and sign
coefficient are
$$
     R_j(0,0)=\frac{AN-(1+j)\kappa^2/2}{D},\qquad
     z_j=\frac{((1+j)A-N)\kappa}{\sqrt2 D}
$$
by [the no-contact inverse](BETA.md#first-derivative-of-the-wall-return).
All entries are real. Form the symmetric joint
matrices $D_j$ by the [two-variable subtraction](../d4_domain_reader_20261219/JUNCTION.md#joint-response).
Write $a_j=\det D_j$, $b_j=\sqrt2 z_j(D_j)_{11}$.
Then
$$
      (d_p^{\rm av},2d_q^{\rm av})=
             (a_0-C b_0/\sqrt2,\ a_1-C b_1/\sqrt2).
$$

The [verifier](equal_source.py) checks (30) gives
$C>0.43$ on all four paths. The target $\eta$ is
between $1.23$ and $1.5$. On the whole interval
$1/10\le\kappa\le1/5$, $a_1<0$ and $b_1>0$.
This is a rational-function test. Substitute
$\kappa=(1+2x)/(10+10x)$ and check positive
coefficients of both numerator and denominator
for $-a_1,b_1$, with equal degrees in each fraction
to include $x=\infty$. Thus $d_q^{\rm av}<0$.
At $\kappa=1/10,1/5$ the two signs of
$2\eta d_p^{\rm av}+2d_q^{\rm av}$ are respectively
positive and negative at every corner of
$[1.23,1.5]\times[0.43,1]$ in $(\eta,C)$.
The expression is affine in each coordinate
separately. Hence a root (29) exists, and
$d_p^{\rm av}>0$ there.

## Costs and checks

There are three high, eight walk, four source and
four data reversible pairs, eight diagonal bond
positions and the indicated field. In the short
source (6), $\sqrt2 p$ and $\sqrt2 q$ each have
unit-modulus entries. The two data transitions
per equal-group block have magnitudes
$|\lambda e\pm\lambda^2 L|$ with
$0.0046<e<0.0143$ by the [same bounds](equal_source.txt)
on $-\sqrt2 z_0$ and $d_0d_n E/O$. The ratio of
the $U/2$ high exchange to a unit walk survives
constants, gradients and rescaling. In the unsplit
families, normalizing $h_{00}=1$, there are three
other hops, mass, price, wall gap, $\kappa,e$ and
two scales, ten real controls plus any field.
The split term would add one. The critical relation
and (29) constrain two controls. Specifying the
walk still needs many digits, and tuning the
correlation-dependent ratio is essential for
reproducing these particular narrow crossing windows.

Run `python3 equal_source.py` here with
[python-flint](requirements.txt), about a second.
The [output](equal_source.txt) includes all the
corner margins and path bounds. See also the
[independent dense check](EARLY_LINK.md#direct-checks).
The active zero certificates are those of the four
linked examples. No fixed-coupling CFT conclusion
is drawn.

Codex GPT-6, 2026-12-19. No independent review.
