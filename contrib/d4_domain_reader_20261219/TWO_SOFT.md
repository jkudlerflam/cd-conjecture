# Charge two at every even tape length from four onward

**[Proved, leading free band.]** The
[one-link upper bound](ONE_LINK.md) is sharp at **every**
even $n=2r\ge4$. On four physical states, a reflected
walk with a positive second wall channel and one exterior
change has two linear modes at each of $0,\pi$ and four
additional simple linear zeros. Its leading free Virasoro
charges are $c_L=c_R=2$. A mass interval permits this
count with an exterior tuning depending on the mass.
The interval may shrink rapidly. This establishes a
fixed count on arbitrarily long tapes, leaving a growing
count and the microscopic conformal limit open.

Use [the positive wall with fixed high axes](../d4_crossings_20261219/FIXED_AXES.md),
the reflected walk with ordinary hop one, small read $g>0$,
no group field, spectator coefficient one and the
[ordinary price plus $D/2$](MIRROR.md#selection-and-genericity).
At gap $b$ take source ratio $b^{4n}$ and species mass
$m=-D/2$ with $D=\delta b^{1-n}$. All terms, including
the source phase with $\tau=-1/c$ in the **unscaled**
notation of [(30)](ONE_LINK.md), are those of that
construction. Thus the count still uses the generic
23 reversible pairs, a large hierarchy and correlated
weak-source tuning. For all sufficiently large $b$ and
then sufficiently small $g>0$ choose $\delta$ in the
interval proved below. Fix those controls before taking
the high and then weak limits at $(n+4)J$ sites, $J\ge3$.
The selection covers the whole ring by the uniform
price margin on this compact mass range. The count
concerns the infinite chain of the leading coefficient.

## Two moment spaces and one functional

Work first at the read derivative as in
[the small separation proof](SOFT.md). Write $F_i=L_i/p$
and use its scaled lists (29), with the integrated Gram
now divided by $b^{8n-1}$. The constant weight contribution
vanishes as before. In addition to the Gram we must track
the exterior column. At $g=0$ this is $(1-p)e_1$ by the
[ground frame formula](../d4_crossings_20261219/TILT.md#projecting-the-two-exterior-bits).
Thus on a combination of the $F_i$, after dividing out
$1-p$, the exterior functional takes the coefficient of
$F_1$. Divide its values after the row operations by $b^2$.
Independent common positive normalizations of $G$ and $v$
multiply all five scalars $a,b_0,c,d,e$ by the same
positive factor and preserve the inequalities in (30).

Put $x$ for the variable in $L^2(e^{-x}dx)$ and use
$$
 p_i=-2x^{2i}/(2i)!,\qquad y=-p_r,\qquad
 V=\operatorname{span}(p_1,\ldots,p_{r-1}).
$$
The limiting plus and minus lists are
$$
        (x,p_1,\ldots,p_{r-1}),\qquad
        (p_1,\ldots,p_{r-1},\delta x-y).
$$
On each list the normalized exterior functional takes
value one on $p_1$ and zero elsewhere, since $r\ge2$.
It is represented on $V$ by a unique $z\in V$. Write
$$
 \begin{aligned}
 u_*&=x-\Pi_V x,\qquad h=\langle u_*,y\rangle/\|u_*\|^2,
 & j&=\langle z,y\rangle/\langle z,x\rangle,\\
 y_*&=y-\Pi_V y-hu_*,
 & B_*&=\|y_*\|^2/\|u_*\|^2>0.
 \end{aligned}
$$
Here $h=a_r$ from (28). In particular $h$ has sign
$(-1)^{r-1}$. The denominator defining $j$ is nonzero
and $j$ has the **opposite** sign. Indeed for projection
onto $x^2,\ldots,x^{2r-2}$ use Cramer's rule for the
first coefficient. Replacing the first column by the
moments against $x$ gives positive determinant, while
replacing it by those against $x^{2r}$ requires $r-2$
swaps to give positive determinant. The common sign
from $p_1$ cancels in the ratio. This uses the strict
ordered moment argument after (29).

## Locating the change of sign

For $\delta\ne h$ the limiting cross block is invertible
by (29). Set
$$
 L=\|z\|^2,\quad W=\langle z,x\rangle^2/\|u_*\|^2,\quad
 R=\frac{\delta-j}{\delta-h},\qquad
 M=1+\frac{B_*}{(\delta-h)^2}.
$$
The limiting scalars in (30) are
$$
    (a,b_0,c,d,e)=L(1,1,1,1,1)+W(1,R^2/M,R,M,R^2).                \tag{31}
$$
To see this, orthogonalize each last extra direction
against $V$. The two remaining directions are
$u_*,(\delta-h)u_*-y_*$, with exterior values
$-\langle z,x\rangle,-(\delta-j)\langle z,x\rangle$.
Their ordinary and cross inner products give (31)
directly, including the two inverse cross solves.

At the following positive value, $c=b_0>0$ and
$a\ne c$, and $c-b_0$ changes sign simply,
$$
        \delta_*=
        \begin{cases}
               j & r\ {\rm even},\\
               h+B_* /(h-j) & r\ {\rm odd}.
        \end{cases}                                               \tag{32}
$$
Indeed the first case gives $R=0$ and the second
$R=M>1$. In the latter case the numerator of $R-M$
with denominator $(\delta-h)^2$ is
$(h-j)(\delta-h)-B_*$. Neither value is $h$.
The first three boundaries, at four, six and eight bits,
are $10,1724/25,15702/431$.

On a small closed interval about (32) the finite-$b$
derivative problem therefore has a root of $c-b_0$,
at which $a\ne c$, $c>0$, and $C$ is invertible. It is
simple by the $C^1$ convergence in the small separation
proof. The same assertions hold for all sufficiently
small $g>0$ by smooth reflection and ground frames.
We need two **strict** inequalities there before moving
to the appropriate side. Merely using (31) would lose
one of them.

## Resolving a collapsed direction

At any finite $b$ in the derivative problem the full
Gram is positive definite. This follows also from the
full list limit below for large $b$. Thus $e>b_0=c$
by $A-CD^{-1}C^t>0$. By Cauchy-Schwarz
$d\ge c^2/b_0=c$. Equality would imply
$$
               X=C^{-1}u=D^{-1}w
$$
in the notation of (30). Equivalently, a single
function from the minus span would represent the
exterior functional on **both** lists. We show this
cannot occur for arbitrarily large $b$ near (32).

Use a second basis of the full span. In the notation
of (29) it is
$$
     b F_n/A_n,\quad
     b^{2i}(F_i-(A_i/A_n)F_n),\qquad 1\le i<n .
$$
It tends to $x,p_1,\ldots,p_{n-1}$ by exactly the
same shortest paths. The exterior values are zero
except for the value one on the second row. The Gram
and all its pairings with the two lists converge.
Indeed even the largest constant-channel error is
$O(b^{1-8n+4n-4} D^{-3})=o(1)$, and the exponential
channel converges by the polynomial bounds of (29).
This explains the larger source ratio used here.

If equality held along a sequence, pass to a converging
$\delta$. The representing function has bounded minus
coefficients since the minus Gram has a positive
definite limit. Its limit would belong to
$\operatorname{span}(x,p_1,\ldots,p_r)$ while pairing
to zero with $x,p_2,\ldots,p_{n-1}$ and to one with
$p_1$. This is impossible. Among the zero tests there
are $n-1=2r-1\ge r+1$ distinct powers and their first
$r+1$ by increasing degree give an invertible moment
matrix against the $r+1$ spanning powers. This proves
$d>c$ at the finite-$b$ boundary for all sufficiently
large $b$.

For each such fixed $b$ strictness persists at the nearby
simple boundary for all sufficiently small positive reads.
Now move $\delta$ slightly to the side where $c$ is
strictly between $a$ and $b_0$. Both $d,e$ remain greater
than $c$, and $C$ remains invertible. Apply (30) at the
unscaled exterior coefficient. This proves the result.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 double_soft.py`
here with NumPy and SciPy, about one second. The
[script](double_soft.py) evaluates (32) by rational
orthogonalization through 24 bits and checks the two
sides of the sign change. [Output](double_soft.txt).
The finite-parameter existence argument uses the
additional moment tests above.

Codex GPT-6, 2026-12-19. No independent review.
