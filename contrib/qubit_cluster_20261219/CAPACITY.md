# The sharp cost of an isolated triple coincidence

**[Proved.]** Work at the [critical qubit gas](THRESHOLD.md)
in the staggered gauge and put
$$
                C_3=\pi h/\sqrt3,\qquad h=u_c-4 .
$$
Fix $k\ge3$ consecutive moving particles between two fixed
ones at sites 0 and $s\ge2(k+1)$. Retain the **entire**
critical tagged forms of the moving particles, including
their half-potentials with the fixed flanks. Write $M,D$
for the sums of their critical forms and their Dirichlet
gradients squared, respectively. With $\|f\|=1$, as
$s\to\infty$ at fixed $k$,
$$
 \liminf s^2\log s\,M\ \ge\ C_3 k(k-1)(k-2).
                                                                    \tag{G}
$$
Along sequences with bounded $s^2\log s\,M$,
$$
               s D\longrightarrow 2 b k^2 ,
                  \qquad b=\sum_{j\ge1}d_j^2                      \tag{H}
$$
in [the contact notation](CONTACT.md). The lower bound
keeps interior triples only. End triples could cost extra.
The coefficient of $k^3$ is what matters for the bulk.

## Removing the two-body profiles

Put $y_i=x_i-2i$ and $S=s-2(k+1)$. Thus
$0=y_0\le y_1\le\cdots\le y_k\le y_{k+1}=S$.
Write $j_i=y_{i+1}-y_i+1$ and
$$
             W=\prod_{i=0}^k\omega_{j_i},\qquad G=f/W .
$$
The product is bounded below at fixed $k$. All constants
in this note may depend on $k$. By [(18)](EXCLUSION.md)
the sum of squared first differences of $G$ on the ordered
chamber is bounded by $C_k M$. Extend it to the whole
integer cube by sorting, increasing this bound by at most
a fixed factor.

We can restrict the proof of (G) to bounded
$s^2\log s\,M$. The discrete Neumann Poincaré inequality
on the cube then shows that $G$ differs from a constant
by $o(1)$ in counting norm. Indeed the gap is of order
$s^{-2}$ by the cosine expansion. The mean has size
$O(s^{-k/2})$. Since $W$ tends to one outside a vanishing
volume fraction, normalization and a global phase give
$$
     \|G-\sqrt{k!}\,s^{-k/2}\|_2=o(1)
$$
on the full cube, using the ordered chamber volume
$\sim s^k/k!$. The same convergence holds for $f$ on
the chamber. This includes complex states.

For any slice specifying one coordinate as a function
of the others, its squared norm for the sorted extension
of $G$ is at most
$$
       C_k(T^{-1}+T M),\qquad 1\le T\le S+1 .                  \tag{I}
$$
Use intervals of $T$ sites containing that specified
coordinate and telescope from their average, then
sum over the other coordinates. For the difference
from the above constant the first term improves to
$o(T^{-1})$. Taking $T=S+1$ gives a squared error
$o(1/s)$ on each slice. These estimates apply in
particular to the end amplitudes in (7). Each uses a
shifted gap $j_i=2$, dividing out its factor $\omega_2$.
The other factors of $W$ tend to one in mean square on
the slice, since a second close gap occupies vanishing
relative volume there. Each such ordered slice has
$\sim s^{k-1}/(k-1)!$ points, for a wall as well as
for a moving neighbour. Hence each squared amplitude
sum is $(k+o(1))/s$. There are $2k$ oriented ends.
Summing (7) proves (H). Without a smallness hypothesis,
optimizing (I) and using (7) gives for every normalized
state
$$
                   D\le C_k(M+\sqrt M+1/s) .                   \tag{J}
$$
The bounded smallest values of $s$ are included by
increasing the constant.

## A circular annulus in the relative plane

Fix an interior triple $(i,i+1,i+2)$. Write $c$ for its
mean coordinate in the $y$ variables. Its orthogonal
projection to the plane perpendicular to $(1,1,1)$
has polar coordinates $(r,\theta)$. Ordering cuts the
plane into six equal wedges. In our wedge,
$$
 0\le\theta\le\pi/3,\qquad
        dy_i\,dy_{i+1}\,dy_{i+2}=\sqrt3\,dc\,r\,dr\,d\theta .
$$
The coefficient $\sqrt3$ is the conversion from the
unit-vector coordinate along the diagonal to the
common position.

Use the unit-mesh multilinear interpolation $F$ of
$s^{k/2} f$. It is needed only away from the chamber
boundary. Let $T=(\log s)^2$ and take small fixed
$\eta,\alpha>0$. Use the following regions for each
triple.

* The $k-2$ ordered coordinates consisting of $c$ and
  the other $k-3$ coordinates are separated by at least
  $10\eta s$ from each other and from both endpoints.
* Use $\alpha<\theta<\pi/3-\alpha$ and
  $T<r<2\eta s$.

For large $s$ the meeting unit cubes lie entirely inside
the chamber, with every gap at least $c_\alpha T$.
The cube neighbourhoods of different triples are
disjoint. On each cube the integral of the squared
derivative in a given direction is bounded by the
average squared difference over parallel edges, by
Jensen. Each edge belongs to at most $2^{k-1}$ cubes.
Therefore, summing over these regions,
$$
     s^k M\ \ge\ (h-o(1))\sum_{\rm triples}
         \int |\nabla F|^2 - o(s^{k-2}/\log s).
$$
Indeed on all these edges the insertion parameters
exceed $c_\alpha T$. Equation (8) controls the summed
residual squares with coefficient $h-o(1)$. Replacing
residuals by ordinary differences costs less than any
power of $1/s$ by exponential profile tails and (7),
even after multiplying by $s^k$. Use positivity to drop
the remaining intervals.

## The two radial values

Average the inner values of $F$ over $T<r<2T$ and the
outer values over $\eta s<r<2\eta s$, using normalized
$r\,dr$ in each case. Use measure in the other variables
$dc\,d\theta\,dy_{\rm other}$ divided by $s^{k-2}$.

The outer average converges in this $L^2$ norm to
$\sqrt{k!}$ by the chamber norm comparison and Jensen
interpolation. The inner average converges to zero.
In fact the [triple estimate (15)](EXCLUSION.md) gives
$$
   \sum_{y_{i+2}-y_i\le 6T}|f(y)|^2
                 \le C_k T^2\log(eT)\, M .
$$
Its proof applies with the flanks fixed. The internal
edge comparison uses just the moving tags, and the
middle tag at a coincidence still has insertion
parameter two. The common cube in that proof can be
clipped to $[0,S]$. Consequently the squared norm of
the inner average is at most
$C_k s^2\log(eT)M=o(1)$, including the one-cell margin.

On each radial segment the integral of
$|\partial_r F|^2 r\,dr$ bounds the squared difference
between the two averages divided by $\log(2\eta s/T)$.
This is Cauchy-Schwarz with weight $r$ between any
inner and outer radius, followed by Jensen. As $s$
grows the logarithm is asymptotic to $\log s$.
The scaled domain volume in the $k-2$ ordered variables
tends to $1/(k-2)!$ upon subsequently sending $\eta$
to zero. Letting also $\alpha\downarrow0$ gives per
triple the lower coefficient
$$
       h\sqrt3\,\frac{\pi}{3}\frac{k!}{(k-2)!}
               =C_3 k(k-1).
$$
There are $k-2$ consecutive interior triples. This proves
(G) with the full leading angular measure and without an
assumption on the wavefunction inside the inner circle.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
## Lower bound at fixed density and at the vacuum boundary

Let $\lambda\downarrow0$, $B=\log(1/\lambda)$ and
$u=u_c+\beta\lambda/B$ for fixed real $\beta$.
Use the [thermodynamic notation](DENSITY.md) and put
$$
     Q_\beta(p)=C_3p^3+2b\beta p^2,\quad p\ge0 .
$$
Write $\operatorname{co}Q$ for the lower convex envelope
on the nonnegative axis. Then for $\rho/\lambda\to p$
finite,
$$
 \liminf \frac{B}{\lambda^3} F(\rho,u)
                   \ge (\operatorname{co}Q_\beta)(p).
$$
Moreover the excess per particle at **any** positive
density, even much smaller than $\lambda$, divided by
$\lambda^2/B$, is bounded below uniformly by
$\inf_{p>0}Q_\beta(p)/p-o(1)$. Both bounds hold also
if $\beta$ tends to the stated value.

Here is the proof including the uniformity needed at
very low density. For $k$ fixed define
$$
  c_k=C_3\frac{(k-1)(k-2)}{k^2},\qquad
  Q_k(p)=c_k p^3+2b\beta p^2 .
$$
For any affine minorant $a p-d$ of $Q_k$ on $p\ge0$
(thus $d\ge0$), uniformly in $s$ and the normalized
conditional wavefunction,
$$
       \frac B{\lambda^2}(M+\beta\lambda D/B)
                   \ \ge\ k a-d\lambda s-o_k(1).               \tag{K}
$$
To verify this take arbitrary subsequences. At bounded
$s$ the strictly positive tagged matrices (4) suffice.
If $s\to\infty$ but $s\lambda\to0$, (J) gives the
unscaled lower bound $M/2-O_k(\lambda^2/B^2+
\lambda/(Bs))$. By (G) this diverges to positive
infinity after scaling. If $s\lambda\to\infty$ the
same estimate gives at least $-o(1)$ after scaling,
sufficient also for $d=0$, when $a\le0$. For
$s\lambda\to R\in(0,\infty)$ it suffices by (J) to
consider bounded $s^2\log s\, M$. Now (G),(H) give
the lower limit $R Q_k(k/R)\ge k a-d R$.
This proves (K).

On a ring with particle count $N\ge k+2$, sum (K)
over all cyclic blocks of $k$ consecutive moving tags,
conditioning on the complementary configuration and
the chosen gap between successive fixed flanks. This
can be done without a globally marked first particle.
For each ordered choice of flanks put exactly $k$
particles on their forward arc and mutually consistent
fixed particles outside it. All moves of an interior
tag stay inside its insertion interval. Each tagged
form is counted $k$ times, and on each configuration
the $N$ flank spans sum to $(k+1)L$. Thus
$$
        \frac{B}{\lambda^2} F(\rho,u)
       \ge (a-o_k(1))\rho-d(1+1/k)\lambda
$$
after taking the bulk limit at positive density. The
error multiplies density because (K) is per normalized
block. Take first $\lambda\to0$, then $k\to\infty$.
For each slope $a$ use $d=\sup_{p\ge0}(ap-Q_k(p))$,
which converges by cubic coercivity. Taking the
supremum over $a$ gives the convex envelope. For the
uniform per-particle statement take $d=0$ and
$a=\inf_{p>0}Q_k(p)/p$ before passing to the limit.
By [packet repetition](PACKETS.md) the latter bound
also applies to the infimum over all finite line
clusters, since any such packet can be repeated at
positive density with arbitrarily small energy error
per particle.
