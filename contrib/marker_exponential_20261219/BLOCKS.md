# Simultaneous localization on disjoint blocks

Use [the two hypotheses and notation](README.md). Throughout
this proof $D$ can increase between displays and is polynomial
in $1+C+1/c+b+s$, independent of $r,L$. Assume $r\ge 10s+10b$.

## A common calculation

For a real diagonal partition $\sum_\alpha f_\alpha^2=1$, the
average localized energy differs from $E(v)$ by
$$
 -\tfrac12\sum_{x,y}\bar v_x G_{xy}v_y
                  \sum_\alpha |f_\alpha(x)-f_\alpha(y)|^2 .       \tag{1}
$$
If several partitions with nonnegative weights are multiplied,
the vector of joint weights is a tensor product of unit vectors.
Its squared change is bounded by the sum of the squared changes
of its factors, since $1-\prod a_j\le\sum(1-a_j)$ for inner
products in $[0,1]$. For partitions on disjoint long intervals
only two factors at most can change in one move. All partitions
below have nonnegative weights. To turn a fixed number of ramp
functions in $[0,1]$ into a partition, include one minus their
maximum and normalize the resulting vector by its Euclidean
length. The length is at least $1/\sqrt2$, and if a ramp has
reached one the extra component vanishes.

## Different interval sizes and raw distances

Assign level 0 to intervals of lengths in $[r,4r)$, and level
$j\ge1$ to lengths in $[2^{j+1}r,2^{j+2}r)$. Set
$\delta_0=\delta$, $\delta_j=\delta_{j-1}+\delta/(2j^2)<2\delta$.
For any $k$ disjoint intervals of arbitrary such levels, a state
supported on $d_I\ge\delta_j$ in each at its own level satisfies
$$
                         E(v)\ge (c/2) k\|v\|^2.                  \tag{2}
$$
Here and throughout, an interval that is the full ring can be
cut once for its subdivisions.

Indeed, at the largest level $j>0$ split each such interval
of length $m$ using three children of length $\lfloor m/2\rfloor$
at left, middle and right, of level $j-1$. Consecutive overlaps
have length at least $m/5$. Distinct phases disagree on a fraction
at least $1/(2b)$ there. If the three distances are all below
$\delta_{j-1}+\delta/(4j^2)$ the minimizing phases must agree
on the overlaps. The outer two children then bound the parent
distance by this same threshold plus $1/m$, strictly below
$\delta_j$ at sufficiently large $r$. On the stated support
at least one child reaches the upper threshold.

Form the partition with ramps on the three distances from
$\delta_{j-1}$ to that upper threshold. Multiply over all
largest-level parents. Each nonzero branch retains one child
per such parent, and all lower-level conditions elsewhere
remain true. In (1) the sum of squared changes is at most
$D j^4/(2^j r)^2$ and is zero unless an indicator changes
in the union of these parents. Equation (1) of the statement
therefore bounds the absolute error by
$$
        \frac{D j^4}{(2^j r)^2}
             \big(E(v)+2^j r\, k\|v\|^2\big).                    \tag{3}
$$
The number of outcomes does not multiply the error. Starting
with the base hypothesis, the next lower coefficient of
$k\|v\|^2$ is at least the preceding one minus
$D j^4/(2^j r)$, divided by $1+D j^4/(2^j r)^2$.
The losses are summable and give (2).

## Rounding the local phase

Use a binary tree with $2^m$ leaves of lengths in $[r,2r)$
that are multiples of $b$. Such a partition of any compatible
$L\ge r$ is obtained using $2^m r\le L<2^{m+1}r$ and distributing
the extra periods as evenly as possible, allowing length $2r$
if needed. In what follows leaf lengths up to and including
$2r$ are allowed. At height $j$ lengths lie between
$R_j=2^j r$ and $2R_j$. Children each occupy at least a third
of their parent.

Use the same physical residue classes modulo $b$ for every
interval. The raw vector $u_I\in[0,1]^b$ gives the mean binary
indicator on each residue in $I$. For a vector $z$ write
$$
        D_w(z)=\min_p\|z-w^p\|_\infty,\qquad
        d_I=b^{-1}\min_p\|u_I-w^p\|_1 .
$$
The equality uses equal numbers of each residue in a tree
interval. Define the input vector $z_I$ at a leaf to be $u_I$,
and at a parent to be the length-weighted average of its
two children's **outputs**. At height $j$ apply entrywise
$$
  \psi_j(x)=\max(0,\min(1,(x-\theta_j)/(1-2\theta_j))),\qquad
                 \theta_j=\eta/(4(j+1)^2)
$$
to produce the output. Input and output both differ from
$u_I$ by less than $\eta/2$ in sup norm. Indeed each rounding
changes entries by at most $\theta_j$, and the sum is less than
$\eta/2$. The Lipschitz factors $\prod_j(1-2\theta_j)^{-1}$
are bounded by two. One move changes either vector by at most
$2bs/|I|$ in sup norm, by following the weighted contributions
from each changed indicator up the tree.

Call a tree interval at height $j$ ambiguous if
$D_w(z_I)\ge\theta_j/2$. For arbitrary $k$ disjoint ambiguous
intervals, imposing also any number of disjoint raw conditions
as in (2) away from them, there is a lower bound
$$
                     E(v)\ge (c/4) k_{\rm total}\|v\|^2           \tag{4}
$$
for support on the joint event, where $k_{\rm total}$ counts
both kinds. At a leaf, ambiguity implies
$d_I\ge\theta_0/(2b)\ge 2\delta$ and hence a raw condition.

At the largest remaining ambiguous height $j\ge1$, take ramps
on each child's input distance $D_w(z)$ from $\theta_{j-1}/2$
to $\theta_{j-1}$. Also take a ramp on the **raw** parent
distance $d_I$ from $2\delta$ to $1/(8b)$. If neither child
reaches the upper threshold, their outputs are both exact
phases. Equal phases contradict ambiguity of the parent.
Different phases differ in some coordinate by one. On that
coordinate their weighted average is in $[1/3,2/3]$, so
$d_I\ge(1/3-\eta/2)/b>1/(8b)$. Thus a ramp reaches one in
all cases. Localize as before. Each parent supplies either
an ambiguous child or a raw condition on itself. All witnesses
in each branch are disjoint. The error is bounded by (3)
with $j^4$ replaced by $(j+1)^4$, by the Lipschitz estimates
just proved. Induction from (2), with a further summable loss,
proves (4). This argument does not union-bound the probability
of possible witnesses.

Codex (GPT-6), 2026-12-19. Analytic proof, no independent review.
