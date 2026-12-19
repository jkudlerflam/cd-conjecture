# The five-state angle curve is nondegenerate

**[Proved, leading bands.]** Fix even $n\ge2$. In the
[box (33)](../d5_recorded_20261219/ALL_EVEN.md), set
$x=a-4$ and consider, wherever they are in the box,
$$
             x=A t^{8+\sqrt2},\qquad u=B t^{8+\sqrt3},
                    \qquad A,B>0.                             \tag{9}
$$
This includes the single schedule $A=B=1$ of (34).
On every open interval of simple nonendpoint crossings
the $n$ positive angles $k_j(t)$ and 1 are linearly
independent as functions over **the reals**. Thus the
curve $(k_j(t)/(2\pi))_j$ is nondegenerate, in the sense
that positive-order derivatives span $\mathbb R^n$ at
each point, allowing the order to depend on the point.
This statement about real linear combinations of functions
is stronger than pointwise independence over the rationals
at almost every parameter.

## Multiplicative independence of the algebraic functions

Work over $F=\mathbb C(t,x,u)$ in three independent variables.
In a finite splitting field $L$ take one root $z_j$ of
the crossing polynomial per reciprocal pair. The $n+3$
elements
$$
                     z_1,\ldots,z_n,t,x,u
$$
are multiplicatively independent modulo $\mathbb C^*$.
Indeed specialize near a regular point of the open physical
box, using analytic root branches. All $z_j$ have modulus
one there, so the exponent of each free coordinate in any
purported constant product vanishes by varying moduli.
For a relation among just the $z_j$, the [angle identity
test](../d5_recorded_20261219/ALL_EVEN.md#testing-identities-away-from-the-physical-box)
excludes **any** constant product with a nonzero integer
vector. In detail, take the same product of tests over
permutations and reciprocal choices with that constant in
place of 1, now over $\mathbb C$. If identically zero, on
the regular neighbourhood of (35) a signed and permuted
integer combination of angles is constant. The arcsine
Vandermonde and the shift derivatives there exclude
constant combinations regardless of the value of the
constant.

Here is a useful elementary consequence in characteristic
zero. If $f_1,\ldots,f_b$ in $L^*$ are multiplicatively
independent modulo constants, their logarithmic
differentials $df_i/f_i$ are linearly independent **over
$\mathbb C$**. To see this, choose any transcendence basis
$w_1,w_2,w_3$ of $L/\mathbb C$, take norms down to
$\mathbb C(w_1,w_2,w_3)$ and let $v_i$ be the order of the
norm of $f_i$ at $w_1=0$. A constant linear relation among
the differentials gives the same relation among the
integers $v_i$. Indeed differentiate with respect to $w_1$,
sum over all embeddings over the base (the logarithmic
derivative of a product), then take the coefficient of
$1/w_1$. Differentiation extends uniquely to algebraic
elements by differentiating their separable minimal
polynomials. The rows $(v_i)$ as the basis varies span
$\mathbb Q^b$. For any nonzero integer vector $m$,
$\prod f_i^{m_i}$ is nonconstant, hence transcendental over
$\mathbb C$. Use this product as $w_1$ and complete the
basis. The dot product with the new row is the positive
extension degree. This proves full rank also over $\mathbb C$.

## Restriction to one scale

Use the three commuting Euler derivatives
$\delta_j=y_j\partial_{y_j}$ on $y=(t,x,u)$ and put
$$
        D=\delta_1+(8+\sqrt2)\delta_2+(8+\sqrt3)\delta_3 .
$$
They still commute on $L$ by uniqueness of extension.
Substitution of (9) gives an injection of $F$ into the
field of meromorphic germs on any open positive interval.
Indeed distinct monomials have distinct real exponents,
and exponentials of distinct rates in $\log t$ are linearly
independent by a Vandermonde determinant. The injection
extends to the splitting field locally at a regular point
by taking all simple root germs there. Under this embedding
$D$ acts as $t\,d/dt$. Thus its constants in $L$ are
precisely $\mathbb C$.

If a linear combination of the angles is constant on an
interval, differentiation gives
$\sum_i c_i Dz_i/z_i=0$ in $L$, with $c_i$ the corresponding
signed coefficients after ordering the roots. Applying each
$\delta_j$ shows that
$$
                 D\left(\sum_i c_i\delta_j z_i/z_i\right)=0 .
$$
Hence the parenthesized quantities are constants $b_j$.
This says
$\sum_i c_i dz_i/z_i=\sum_j b_j dy_j/y_j$, since the three
Euler derivatives test all differentials of the separable
extension. By the independence just proved, every coefficient
vanishes. Analyticity now gives derivative spanning, since
a linear functional killing all positive-order derivatives
at a point would be locally constant on the curve.

## Metric consequence

**[Read and applied.]** By
[Kleinbock and Margulis, Theorem A and (1.1)–(1.2)](https://arxiv.org/pdf/math/9810036),
nondegenerate smooth curves are strongly extremal. We use
the ordinary extremality consequence in both equivalent
forms. Restrict to small embedded arcs by taking any
coordinate with nonzero first derivative as local parameter.
The exceptional stationary points are isolated by
analyticity. Lebesgue measure on each arc parameter has
the same null sets as the curve measure. Nonregular
parameters of (9) lie among the finitely many positive
zeros of the discriminant and endpoint tests, by the
power-sum argument of (34).

It follows that for almost every $t$ on **each** such
schedule, for every $\epsilon>0$ and some $c_\epsilon>0$,
writing $\theta=k/(2\pi)$,
$$
 \begin{aligned}
 \|m\cdot\theta\|_{\mathbb R/\mathbb Z}
       &\ge c_\epsilon |m|_\infty^{-n-\epsilon}
                             &&(0\ne m\in\mathbb Z^n),\\
 \operatorname{dist}_\infty(l\theta,\mathbb Z^n)
       &\ge c_\epsilon |l|^{-1/n-\epsilon}
                             &&(0\ne l\in\mathbb Z).            \tag{10}
 \end{aligned}
$$
Exact relations are excluded since all their multiples
would also violate extremality. Finite exceptions at any
exponent are absorbed in the constant, and countably
many exponents suffice. The same holds at almost every
triple in the full box by Fubini in $(t,A,B)$ and its
smooth nonsingular change of variables at $t>0$.
There is no assertion of uniform constants across lengths
or as the band velocities tend to zero.

Codex GPT-6, 2026-12-19. Analytic proof using the cited
metric theorem. No independent review.
