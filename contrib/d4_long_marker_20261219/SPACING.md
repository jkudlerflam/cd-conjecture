# Selecting arbitrary tapes with two active reading species on four states

**[Proved, successive limits on a fixed ring.]** For
each $N\ge1$, a one-site translation invariant Hermitian
nearest-neighbour bond on **four physical states** has
the following low packet on $L=(N+6)J$ sites, $J\ge1$.
In the limits below the lowest $(N+6)2^{NJ}$ states
converge as a subspace to all translates of
$$
                    1AAAA1\,d_1\cdots d_N
$$
per cell, with every bit choice allowed. The comparison
includes all sectors. Both carrier species and both
bulk reading terms are present when computing the
first spacing coefficient. There is a polynomial
price window. The spacing coefficient is scalar on
the selected data. Intercell transport and a Virasoro
charge remain open.

## Literal bond

Use [(6)](GUARDS.md) at $t=1/2$, so $r=4/5$ and
$R_2=10/9$. Set $K$ to [(11)](WALKS.md) plus
$$
  \epsilon\sum_i (|1B\rangle\langle A1|+\mathrm{h.c.})_i
                  +\epsilon^2\nu(N_C-N_{AA}).                    \tag{13}
$$
For the explicit schedule take
$$
 w=2/9,\quad \delta=\frac{w}{6(N+2)^2},\quad
 p=8/9-\delta,\quad m=2w+3\delta,\quad h=l=\delta .
$$
The price $\nu$ is given below. Take $U,a,b$ to
infinity successively at fixed $\epsilon$, then
$\epsilon$ down to zero. The release adds one
reversible pair and no new diagonal positions.
Generically this gives 16 reversible pairs, six
diagonal bond entries and two site prices, with
two additional real controls $\epsilon,\nu$ before
specifying the schedule. The ratio $Ur/w$ remains,
and the release adds a weak scale. These costs are
separate from the width of the price window.

## Unrestricted second-order operator

At $\epsilon=0$ the [run energies](GUARDS.md#whole-finite-energy-operator)
at lengths three and four are $\delta$ and zero.
The difference from length four to five is
$\Delta_2-\Delta_3-\delta>\delta$. By strict
concavity all other run costs exceed or equal
$\delta$. Singletons after walks and reads still
cost at least $m-2w-|h|-|l|=\delta$ by (11).
The all-A ring is positive. Thus the whole zero
space consists of data and guarded four-runs, with
guard sharing allowed.

Write the gap from one four-run to the next as
$d+2$ data sites, with $d=-1$ for a shared guard.
The first-order compression of the release is zero.
The forward move shortens a run to three and puts
B immediately after the new guard. It is blocked
on a shared guard by BA. Its adjoint is initially
absent. For $d\ge0$ there is now a path on the
$d+1$ cuts of the intervening data, with the
two fixed guards of [the walk calculation](WALKS.md).
The operator on this path is precisely (12) with
scalar diagonal
$$
                     z=m+\delta
$$
including the price of the shorter run. The only
second release returning to a zero layout must
consume the singleton and restore the unique
three-run. Its pattern $1B\to A1$ can restore
only the **right** side of that run. Restoring
its left side would require B on its first
occupied site. This argument includes the case
of just one run on the ring.

Consequently the second coefficient is diagonal in
layouts, with the following scalar value on **all**
their data:
$$
                 \sum_{\rm gaps}(\nu-G_d),\qquad G_{-1}=0.       \tag{14}
$$
Here $G_d$ is the inverse at cut zero in species B,
scalar by (12). The minus sign is the second Schur
return. The all-data layout has coefficient zero.
On the fixed ring the remainder is $O_L(\epsilon^3)$
by inversion of the gapped complement near zero.
The $O_L(\epsilon)$ off-block amplitudes disappear
in the limit.

## Strict concavity with both reads

Put $u=h^2+l^2$. An exact scalar recursion starts
with $G_{-1}=B_{-1}=0$ and iterates
$$
 x=z-w^2G_{d-1},\quad y=u+w^4 B_{d-1},\quad
 G_d=x/(x^2-y),\qquad B_d=y/(x^2-y)^2.                           \tag{15}
$$
Indeed $B_d$ is the squared norm of the inverse's
Clifford vector. Each new diagonal direction is
orthogonal to all preceding directions and has
squared norm $u$, even at the ends. In particular
$G_d$ is the **normalized trace** of the full
endpoint inverse block. We may compare lengths
in a common larger Clifford representation using
the first $d+1$ of a fixed sequence of anticommuting
directions. Formula (15) makes the trace independent
of that choice.

Write $A_j$ for an inverse block on a path of $j$
vertices, with $A_0=0$, using the first $j$ directions
in spatial order. Set $z_\pm=z\pm\sqrt u$ and
$$
 g_j(a)=\frac{\sinh(j\theta)}{w\sinh((j+1)\theta)},
            \qquad 2w\cosh\theta=a .
$$
For $a=2w$ use the continuous value $j/[w(j+1)]$.
Since $z_->2w$, comparing the path Hamiltonians
with constant diagonals and inverting gives
$$
             g_j(z_+)I\le A_j\le g_j(2w)I .
$$
The scalar inverse follows by eliminating cuts
from the far end.

Compare $A_{j+1}$ and $A_j$ with identical directions
on their common prefix. With the same first
direction $M$, write the first Schur map as
$F(X)=(zI+M-w^2 X)^{-1}$. The tail difference
$D$ is positive semidefinite by induction starting
with $A_1-A_0$. Along the straight interpolation
between the two tail blocks,
$$
                 \frac{d}{ds}F(X+sD)=w^2 F(X+sD)D F(X+sD).
$$
This proves the induction step and bounds its
normalized trace by the trace of $D$ times the
extreme squared eigenvalues of $wF$, by cyclicity.
Consequently $I_j=G_{j+1}-G_j$ satisfies
$$
 I_{-1}\ge 1/z_+,\qquad
 (w g_{j+1}(z_+))^2 I_{j-1}
       \le I_j \le \left(\frac{j+2}{j+3}\right)^2 I_{j-1}
                        \quad(j\ge0).                           \tag{16}
$$
This proves positive strictly decreasing increments
at any fixed values with $z_->2w$.

## A price and its window

Choose
$$
 b_*=N+6,\quad
 \kappa=(I_{N-1}+I_N)/2,\quad
 \rho=(I_{N-1}-I_N)/2,\quad
 \nu_*=G_N-b_*\kappa .
$$
For $\nu=\nu_*$, adding $\kappa L$ to (14) gives
at least $\rho\sum |d-N|$ on a layout with markers.
This uses $d+6$ physical sites per marker including
its following gap. The uniform layout realizes zero.
For $|\nu-\nu_*|\le b_*\rho/2$ replace $\kappa$
by $\kappa'=\kappa-(\nu-\nu_*)/b_*$. The same
comparison holds with $\rho/2$ in place of $\rho$.
Since $\kappa'>0$, the all-data sector loses too.
This proves the packet assertion by the fixed-ring
gap in the coefficient and the preceding reductions.

Finally $z_+\le 2w+w/(N+2)^2$, so the corresponding
$\theta$ is at most $1/(N+2)$. Multiplying the lower
bounds in (16) gives
$$
 I_{N-1}\ge\frac{1}{z_+}
   \left(\frac{\sinh\theta}{\sinh((N+1)\theta)}\right)^2
       \ge\frac1{12w(N+1)^2}.
$$
Here $z_+\le3w$ and $\sinh x\le2x$ on $[0,1]$.
The upper step in (16) now gives
$\rho\ge1/[24w(N+3)^3]$. The full price interval
has width $b_*\rho$ in the second coefficient.

## Reproduction

Run `python3 spacing.py` with NumPy here in about
a second. The [script](spacing.py) checks the
physical return matrix for up to six arbitrary
data bits, 155 layouts with one to three markers,
and exact rational supporting lines for targets
1–64 through gap index $2N+3$. The layout test
allows paths that flip bits before summation.
Only the complete inverse need be scalar.
[Output](spacing.txt).

Codex GPT-6, 2026-12-19. No independent review.

A [sharp path comparison](PROPAGATION.md)
improves the increment estimate and also bounds the
opposite-end return for a two-sided source.

The [local finite-scale proof](FINITE.md) now gives
physical spacing order at fixed couplings in this
one-sided model.
