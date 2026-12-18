# A real-trajectory criterion for vanishing frozen beta

**[Proved]** This is a finite-dimensional slow-variable argument with
a contracting, possibly infinite-dimensional, remaining variable.
The application uses the [normalized shell map](SHELL.md).
No complex evaluation of a moving cutoff enters.

## Assumptions

Write $x=(g,v)$ for real marginal coordinates, $g$ the vector of
quartics, $v$ the signed velocities in an open domain bounded locally
away from zero. Index steps by $j\ge0$ **increasing** toward the
infrared. In a fixed Banach space let $y$ collect the derivative
increments and irrelevant kernels. Suppress vacuum constants. Use
maps

$$
 x_{j+1}=x_j+B(x_j,y_j),\qquad y_{j+1}=Y(x_j,y_j).            \tag{1}
$$

The first equation holds on a true trajectory. For an independent
history only the second equation is iterated. Make these assumptions
locally uniformly on velocity compacts in the open domain.

1. $B,Y$ are real $C^2$ with bounded derivatives on a small ball.
   $Y$ is a contraction in $y$ with constant $\gamma<1$ and maps
   the ball into itself. At zero remaining variable
   $Y(g,v,0), B(g,v,0)=O(|g|^2)$.
2. For fixed real $v$ a second map $\bar B,\bar Y$ has the same
   contraction and vanishing properties and is holomorphic in $(g,y)$
   on a uniform complex ball. Its dependence on real $v$ is continuous
   there. For real arguments the difference satisfies
   $$
    \|Y-\bar Y\|+|B-\bar B|
       \le C(|g|+\|y\|)|B_v(x,y)| ,                         \tag{2}
   $$
   where $B_v$ denotes the velocity **increment**, not a derivative.
3. For every real direction $a$ in quartic space and every interior
   real $v$, for arbitrarily small positive $t$ there are trajectories
   of (1) of unbounded duration at that $t$, with $\|y_0\|=O(t)$ and
   $$
      g_j=ta+o(t),\qquad v_j=v+o(1)                           \tag{3}
   $$
   uniformly in their duration and $j$. One infinite trajectory for
   each such $t$ suffices. The statements for the application use
   $O(t^2)$ and $O(t)$ errors. A fixed invertible linear change of
   bare quartic coordinates is immaterial.

The reference cutoff, after rescaling by the current shell size,
is identical at each step. It is this autonomy of the map on the
zero-temperature plane that permits using one stationary equation.
It is not asserted for a lattice trajectory with varying curvature or
a final thermal scale.

## Proof

Denote the unique fixed points of the two contracting maps at prescribed
$x$ by $y_*(x),\bar y_*(x)$. They are $O(|g|^2)$ in norm. Define

$$
 F(x)=B(x,y_*(x)),\qquad \bar F(x)=\bar B(x,\bar y_*(x)).
$$

The second fixed point and $\bar F$ are holomorphic in $g$ at fixed
real $v$ by uniform convergence of the iterates. The real fixed point
is $C^2$ and $\|D_x y_*\|\le C|g|$, by the inverse
$(I-D_yY)^{-1}$ and vanishing to second order. Comparing the two
fixed points using (2) **at $y_*$** gives

$$
 \|y_*-\bar y_*\|\le C |g||F_v|/(1-\gamma),\qquad
 |F-\bar F|\le C'|g||F_v| .                                  \tag{4}
$$

Consequently $|F|\le2|\bar F|$ and $|F-\bar F|\le C''|g||\bar F|$
at small coupling. This relative bound rules out a nonzero flat
remainder when the analytic comparison map vanishes.

Suppose some Taylor coefficient of $\bar F$ is nonzero. Take the
least degree $m\ge2$ for which this occurs anywhere in the open
velocity domain. Its homogeneous polynomial is nonzero on some
real direction $a$ at an interior velocity $v$. Along the actual
trajectories of (3), uniform holomorphy and continuity of the
coefficients give, by (4),

$$
 F(x_j)=t^m c+o(t^m)\quad\text{uniformly in }j,\qquad c\ne0.  \tag{5}
$$

All lower-degree polynomials vanish throughout the domain. This
last fact is important when the velocities vary. For
$e_j=\|y_j-y_*(x_j)\|$,

$$
 |B(x_j,y_j)-F(x_j)|\le C e_j,\qquad
 e_{j+1}\le\gamma e_j+C t\,|B(x_j,y_j)|.
$$

Use (5) in the second inequality and absorb $Ct e_j$. For a fixed
$\gamma<\gamma'<1$ and all small enough $t$ this yields

$$
 e_j\le C t(\gamma')^j+C t^{m+1}.
$$

For fixed sufficiently small $t$ every sufficiently late step
therefore has a component along $c$ of at least $|c|t^m/2$ in the
unit direction. The actual map is real, so $c$ is real by (4).
Summing over arbitrarily many steps contradicts (3).
Thus all the Taylor coefficients vanish. Holomorphy at fixed
cutoff and (4) prove

$$
                       \bar F=F=0 .                         \tag{6}
$$

In particular mere boundedness of a real smooth flow was not used
to infer analyticity. Both the near-identity control (3) and the
relative comparison (4) are essential to this argument.

## Constant histories and dependent velocities

Prescribe both $g,v$ at every step and solve the remaining recursion
from any admissible $y_0$. By (6) and contraction,

$$
 |B(x,y_j)|\le C\gamma^j\|y_0-y_*(x)\|.                       \tag{7}
$$

This is the fully frozen estimate. In a recursion freezing only $g$
and updating $v$, the proof of the $e_j$ inequality above still holds
with $F=0$, since the actual displacement is now bounded by $|B|$.
Thus (7) holds with any slightly enlarged $\gamma'<1$ for small $g$.
The sum of the velocity changes is $O(t)$ when $|g|+\|y_0\|=O(t)$,
so the iteration stays in a slightly larger velocity compact. The
same bootstrap applies when neither marginal coordinate is frozen,
starting within that tube. There is no need to invert a limiting
velocity map for the full-history conclusion.

For the sharper quartic prefactor use the splitting $y=(y_{<6},y_{\ge6})$
by external field degree, with the derivative increments in $y_{<6}$.
The shell map has

$$
 D_{y_{<6}}Y_{\ge6}(0,v,0)=0,\qquad
 D_{y_{<6}}B_g(0,v,0)=0 .
$$

A single insertion of at most four fields cannot create six.
A single irrelevant quartic with all legs external still has zero
local part, and a single quadratic cannot create four. Suppose
$\|(y_0)_{\ge6}\|=O(t^2)$. With $\epsilon_j=y_j-y_*(x_j)$, the
restriction to degrees at least six has norm at most
$\gamma \|(\epsilon_{j-1})_{\ge6}\|+Ct\|\epsilon_{j-1}\|$,
including motion of the fixed point. The coordinate projections
have norm one. Geometric convolution now gives, for some $\sigma<1$,

$$
 |B_{g,j}|\le Ct^2\sigma^j,\qquad |B_{v,j}|\le Ct\sigma^j .   \tag{8}
$$

This covers the reference initialization and the pure local
initialization. A general first-order six-leg endpoint would allow
only the first-order prefactor in (7).

Finally with an arbitrary independent history, two solutions with
the same initial state and a change at one scale $k<j$ obey
$\|\partial_{x_k} y_j\|\le Ct\,\gamma^{j-k-1}$ inside the small tube.
Here $D_xY=O(t)$ by the vanishing hypothesis. At $k=j$ the direct
derivative $D_x B$ is $O(t)$. A common real change of the entire
history has uniformly bounded first and second derivatives by
geometric iteration, since the highest derivative is multiplied by
$D_yY$ at every step. Differentiating the marked product inserts at
most $j-k$ bounded factors, absorbed by slightly enlarging $\gamma$.
At constant histories the real common derivative of (7) also
decays. For example use a real difference quotient of step
$\gamma^{j/2}$ on an interior box and a bounded second derivative,
or differentiate the difference from the stationary fixed point.
The initialization for independent-history marks can be held fixed.
These estimates address ordinary marginal flows and their history
marks. No source or vacuum-energy estimate is part of this criterion.
