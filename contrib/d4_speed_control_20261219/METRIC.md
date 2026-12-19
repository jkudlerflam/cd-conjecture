# The first momentum collision for the four-state walk

**[Computer-assisted proof with a metric theorem.]** Take
$n=6,8,10,12$ and the [split bond](SPLIT.md) in the specified
unrestricted high then weak limits. Use the free spin chain
of the first active coefficient, including the spectator
bands when they occur at that order. One may also use the
[17-pair tie](TIED.md) at six and eight bits. Write $J$ for
the number of cells and $k=(k_a)_{a=1}^n$ for the positive
crossing angles. Use the region with all crossings simple,
distinct and inside $(0,\pi)$.

* Fix the other parameters at the [explicit values](EXAMPLES.md)
  and vary just $t$ of (3), positive for the tie. At the four
  specified rational values of $t$ the $n$ derivative vectors
  of orders $1,\ldots,n$ of $k(t)$ are linearly independent.
  This holds except at finitely many algebraic $t$ in the region.
* For almost every such $t$ the lowest energy window above
  the spin ground containing both spin parities at one
  common cell momentum has width
  $$
                E_{\rm meet}(J)=J^{-n/(n+2)+o(1)} .               \tag{5}
  $$
  The same conclusion holds almost everywhere in the
  [full control boxes](TIED.md#full-independence-with-an-arbitrarily-small-speed-spread)
  restricted to simple crossings, hence also on open sets
  with speed ratio as close to one as desired.

The four exponents are $3/4,4/5,5/6,6/7$. The scale in
(5) refers to each fixed symbol and energy in its own
units. We make no uniformity claim as a pocket closes.
The almost-everywhere conclusion does not specify the
collision exponent at the rational inputs themselves.

## One finite field per length

Use the [ground-field calculation](INDEPENDENT.md#field-of-the-calculation),
put $t=t_0+h$ with $t_0$ the specified rational value and set
$$
     F_h(z+z^{-1})=\det(zB-z^{-1}B^t+(t_0+h) C).
$$
This has degree at most $n$ separately in $y=z+z^{-1}$
and $h$. Over the ground field form the algebra
$L=K[u]/F_0(u)$, using a formal indeterminate for the
quotient and the same letter $u$ for its image.
Compute $Y(h)=u+O(h)\bmod h^{n+1}$ in $L$ by
$F_h(Y(h))=0$. The coefficient at each positive order
is determined by division by $F'_0(u)$, the derivative
with respect to the argument. Also compute
$$
    R=\frac{4-Y(h)^2}{4-u^2},\quad S(0)=1,\quad
                       R S^2=1\bmod h^n .
$$
The $n$ columns of the test are the coefficients of
$Y'(h)S(h)$ in orders $0,\ldots,n-1$, written in the
basis $1,u,\ldots,u^{n-1}$.

Evaluate the rows at $u_a=2\cos k_a(t_0)$ by multiplying
on the left by their nonsingular Vandermonde matrix.
Then row $a$ records precisely the Taylor coefficients of
$$
                   -2\sin k_a(t_0)\, k'_a(t_0+h).
$$
All row factors and column factorials are nonzero.
Thus our test is equivalent to the asserted derivative rank.

Reduce at the first simple-root place for $F$ in each
[independence test](independent.txt), where $t_0=1$
modulo $p$ and $F_0$ is irreducible of full degree,
avoiding $\pm2$. The place refers to a simple root of
the **path** determinant. It applies to the actual ground
field by the proved path irreducibility. The leading
coefficient, both polynomial divisors and 2 are units,
so all the foregoing operations reduce. The verifier
interpolates $F_h$ at $h=0,\ldots,n$ and checks both
series identities.

| $n$ | $p$ | path root | determinant modulo $p$ |
|---:|---:|---:|---:|
| 6 | 163 | 3 | 30 |
| 8 | 113 | 82 | 71 |
| 10 | 271 | 133 | 25 |
| 12 | 409 | 43 | 84 |

In particular each characteristic-zero test is nonzero.
Repeating symbolically at a variable $t_0$ gives a rational
function over $K$, hence only finitely many exceptions.
For the full boxes the same finite calculation uses
addition, multiplication and rational inverses of the
coefficients of $F_h$ (polynomial division and matrix
inversion in the power basis suffice). Clear denominators.
Both the numerator and denominator are real analytic in
the controls by [ground projection analyticity](TIED.md#full-independence-with-an-arbitrarily-small-speed-spread)
and nonzero somewhere on the connected box. Their zero
sets have measure zero. By Fubini the rank conclusion
therefore holds for almost all $t$ at almost every
fixed choice of the remaining controls.

## Consequences for the spin ring

**[Read and applied.]** On the full-rank arcs use
[Kleinbock and Margulis, Theorem A and (1.1)–(1.2)](https://arxiv.org/pdf/math/9810036).
The curves $\theta=k/(2\pi)$ are analytic and nondegenerate
by the first $n$ derivatives. Restrict to countably many
embedded arcs using a coordinate with nonzero derivative.
The theorem gives strong extremality, hence for almost
every parameter and every $\epsilon>0$
$$
 \begin{split}
 \operatorname{dist}(a\cdot\theta,\mathbb Z)
    &\ge c_\epsilon |a|_\infty^{-n-\epsilon}
                           \quad(0\ne a\in\mathbb Z^n),\\
 \operatorname{dist}_\infty(l\theta,\mathbb Z^n)
    &\ge c_\epsilon |l|^{-1/n-\epsilon}
                           \quad(0\ne l\in\mathbb Z).
 \end{split}
$$
See also the [five-state argument](../majorana_odd_weight_20261219/CURVE.md#metric-consequence).
Use Fubini for the box assertion. The
[ordinary seam](../d4_crossings_20261219/MATCHING.md#thermal-comparison)
and [signed active seam](../d4_crossings_20261219/TWO_BLOCKS.md#reference-on-the-suffix)
are both minus total reference spin parity. The additional
term in (3) is a translation-invariant intracell bilinear
in the active coefficient. The remaining spectator modes
are gapped, even in the tied case at fixed positive $t$.
There are exactly $2n$ transverse zeros, with opposite
partners and no endpoints. Thus all hypotheses of
[the spin collision theorem](../majorana_odd_weight_20261219/COLLISION.md)
hold, proving (5). The statement uses cell translation
within any one perfect-layout origin.

In particular, below $J^{-n/(n+2)-\delta}$ for any
$\delta>0$ and all sufficiently long rings, every
translation-invariant operator compressed to this window
preserves both the entire charge vector and signed
oscillator level. Its odd part compresses to zero.
At the specified rational parameters this last selection
rule holds at least in each fixed $K_0/J$ window by
[exact separation](../majorana_odd_weight_20261219/MOMENTUM.md)
and [pointwise independence](INDEPENDENT.md). These are
kinematic restrictions on the free spin projection.
They do not settle interacting stability.

## Reproduction

Run `python3 independent.py` and `python3 jets.py`
here with [the listed dependencies](requirements.txt).
The [series check](jets.py) takes under one second.
[Output](jets.txt). Codex GPT-6, 2026-12-19.
No independent review.
