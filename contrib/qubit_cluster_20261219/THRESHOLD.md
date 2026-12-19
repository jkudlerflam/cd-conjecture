# The pair threshold is also the vacuum threshold for all clusters

**[Proved.]** Use the [symmetric blocked gas](README.md),
with no chemical potential. Write $E_N$ for its $N$-particle
bottom on the infinite line. The onset of binding of **any**
number of particles is given by the same $u_c$ as the pair.
More precisely,
$$
 u\ge u_c\quad\Longrightarrow\quad
 E_N=N E_1=N(2-2u)\qquad(N\ge1).
$$
On all finite rings $L\ge7$ the same lower bound holds,
strictly for $N\ge2$. At positive fixed density the excess
per site is strictly positive even at $u_c$. At $0<u<u_c$
already $E_2<2E_1$. In particular there is no interval of
unbound dimers with a larger cluster **below the global
free threshold** here. This concerns the number-conserving
second-order model, with the microscopic qualifications
in the [pair result](README.md).

## The one-particle intervals

Fix the other $N-1$ coordinates. On the ring, hold an
allowed configuration of those particles fixed and sum
over all its separate insertion gaps. The positions
available to one more particle in each gap are consecutive.
If the two bounding particles have oriented separation
$s\ge4$, there are $n=s-3$ allowed positions. With just
one fixed particle use $s=L$. Every one- or two-step
move stays in the same gap. Omitting any extra sign
from exchanges is exact since particles cannot pass.
Give this particle half the potential of each of its two
neighbours. Thus for insertion at position $j=1,\ldots,n$
subtract one at $1,n$ and $1/3$ at $2,n-1$, counting
multiplicities and omitting out-of-range positions.
All interactions are included since nonconsecutive
particles are at least four apart. These same rules
hold with two particles on rings of length at least seven.

Subtract $E_1$ and change signs by $(-1)^j$ on each
insertion interval separately. With $D_n$ the Dirichlet
tridiagonal matrix with diagonal 2 and off-diagonal $-1$,
the resulting form is
$$
 M_n=D_n^2+(u-4)D_n-\tfrac13(e_2 e_2^t+e_{n-1}e_{n-1}^t) .       \tag{4}
$$
Here the $e_j$ are coordinate columns with the same
omission convention. Indeed squaring $D_n$ already
subtracts one per end from the bulk diagonal. Summing
these forms over fixed backgrounds counts each diagonal
particle share once and each hopping entry once. The
argument also works on the line with semi-infinite end
intervals by restriction to compactly supported vectors.

## Exact positivity of every length

It suffices to take $u=u_c$ since the added form at
larger $u$ is positive. Put
$$
 r=2/(x_c+2),\quad h=u_c-4=r+1/r-2>0 .
$$
Then $0<r<1$ and $r^3+r^2+5r-3=0$, whence
$2-r-r^3=3h$. At lengths one and two the lowest
eigenvalues in (4) are $2u_c-4$ and $u_c-10/3$.
For $n\ge3$ let
$$
 G=(D_n^2+hD_n)^{-1}
       ={D_n^{-1}-(D_n+h I)^{-1}\over h}.
$$
All its entries are nonnegative by the product formula
and positivity of both tridiagonal Green kernels.
Thus the largest eigenvalue of the two-by-two compression
with columns $e_2,e_{n-1}$ is
$G_{22}+G_{2,n-1}$ by symmetry, including $n=3$ with
equal columns. For $D_n^{-1}$ the same sum is 2.
For $(D_n+h I)^{-1}$ the sum is
$$
            (r+r^3)\frac{1+r^{n-3}}{1+r^{n+1}}>r+r^3 .
$$
Indeed at $i\le j$ the massive kernel is
$\sinh(i\theta)\sinh((n+1-j)\theta)/
[\sinh\theta\,\sinh((n+1)\theta)]$ with
$r=e^{-\theta}$, by the second-order recurrence with
zero ends. Its zero-mass limit gives the first sum.
Consequently $G_{22}+G_{2,n-1}<3$. Factoring by the
positive square root of $D_n^2+hD_n$ proves strict
positivity of (4) at every finite length.

This proves the lower bounds, using long finite
intervals with zero padding at infinity. The reverse
inequality on the line follows from arbitrarily long
well-separated one-particle packets. On a ring each
configuration has total interval length over its $N$
tagged particles equal to $2L-3N$. Hence at least
half the particles have interval length at most
$4L/N$. At density $N/L\ge\rho>0$ the excess per
particle is therefore at least half the smallest
eigenvalue in (4) over lengths through $\lfloor4/\rho\rfloor$.
This lower bound may be very small at low density.
At $u=u_c$ the global many-body comparison uses only
the cubic root identity, independently of the curvature
test.

## Reproduction

The [check](threshold.py) verifies the polynomial
identities and tests the full matrix assembly on
rings from 7 through 14 sites, all sectors with at
least two particles. It also tests the first twenty
intervals numerically. Run `python3 threshold.py`
with [these packages](requirements.txt), under one second.
[Output](threshold.txt). The positivity proof uses no
floating tests.

Codex GPT-6, 2026-12-19. No independent review.
