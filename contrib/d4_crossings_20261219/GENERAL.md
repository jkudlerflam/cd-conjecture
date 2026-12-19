# All nearest-neighbor virtual moves for three four-state reader costs

The [analytic extension](CONTRAST.md) now covers every
positive wall cost and every nonzero mixing below one.
The three determinant sign statements below remain
specific to the indicated costs.

**[Computer-assisted proof, fixed-ring high limit.]**
Use the physical groups X,Y with two bit states per
group, and Pauli axes as in the
[junction](../d4_domain_reader_20261219/JUNCTION.md#physical-bond).
On XY the wrong $00,11$ pair has cost $I+X/2$,
and on YX take $\kappa(I+X\otimes S)$ with
$S=(X+Y)/\sqrt2$. All other high costs vanish.
Let $D$ be their sum, $P_0$ its kernel projection.
Use any one of
$$
                     \kappa=1/10,\ 1/4,\ 1/2 .
$$
Local basis changes within the physical groups are
allowed throughout. Let $W,K$ be **arbitrary**
translation-invariant Hermitian nearest-neighbor
sums including possible site terms. In the high
limit of $UD+\sqrt U W+K$ suppose

* $P_0 W P_0=0$ on all sufficiently long rings,
* the fixed-group blocks of
  $P_0(K-WD^+W)P_0$ act trivially on the free bits
  in both uniform sectors and on arbitrarily long
  alternating runs of X and Y. For the latter test
  take both run lengths large, with **all** allowed
  head and wall indices retained.

Then for every sufficiently long ring, including all
short-run patterns on it, the full finite operator is
the compression of a direct bond plus **at most one**
[junction return](../d4_domain_reader_20261219/JUNCTION.md#reduction).
The virtual source giving that return is
$$
          V=V_0|p\rangle\langle v|,\qquad
       \|p\|=1,\qquad v\in\ker(D|_{YX}) ,
$$
where $V_0$ includes wrong XY and the kernel here
means the allowed space of the single bond.
Set $x=\langle X\rangle_p$, $y=\langle Y\rangle_p$,
$\alpha=3/4+2\kappa$. One needs
$$
             (\alpha+1/2)x+\alpha y=1+\kappa .                 \tag{34}
$$
Every such column and vector is possible. In particular
the entire extra interaction depends on a **single**
wall matrix $|v\rangle\langle v|$. This precludes
independent endpoint shifts from additional virtual
moves under these hypotheses. In the
[signed construction](SIGNED.md#wall-matrix-elements)
a transition to the higher wall label does act on the
data. That mechanism remains available when only the
selected wall is tested.

## Splitting the source

High costs preserve all groups. Split $W$ according
to the set of sites where a group changes. In a
first-order matrix element that set is uniquely
specified by the two group words. In a return to
the same word the two sets must coincide.

1. The block $XX\to YY$ vanishes. Insert it into a
   uniform X run, making a length-two Y run. The two
   allowed exterior pairs are disjoint. Contracting
   the exterior X spins against arbitrary inputs
   in each allowed pair spans the entire corresponding
   Y spin, since the allowed XY vectors use both Z
   indices and the allowed YX vectors use both
   transverse indices. Thus every output component
   vanishes by the first-order test. The adjoint
   vanishes too.
2. For the part $W_0$ preserving all groups, the
   XX and YY blocks are gradients by the uniform
   Pauli test in [the one-site proof](FLIPS.md#interior-of-a-run).
   Subtract their telescoping sum with a block
   diagonal site matrix. The two remaining allowed
   boundary blocks are opposite scalars by testing
   a long X and Y run with independent labels. A
   scalar group gradient removes both. On high
   ground inputs $W_0$ now creates one wrong pair.
   Its fixed-group return is a direct bond because
   the boundaries are disjoint.
3. The part $W_1$ changing one group obeys
   [the cancellation identities](CANCEL.md#reducing-the-interfering-sources).
   Its fixed-group return on a long run cannot act
   jointly on the two free bits straddling either
   boundary. An endpoint flip sees a single high
   cost. A flip adjacent to an endpoint can see
   the boundary but reaches no free bit on its
   far side. Farther flips see only their own
   triples.
4. The remaining part $W_2$ swaps XY and YX.
   A swap out of an allowed pair creates two
   central singletons. Hence it has zero first
   compression even if its central output is allowed.

## The two exterior tests

At a head test the joint exterior Pauli coefficient
$X\otimes S_{-\pi/4}$ on the two free neighbors.
Items 1–3 and $K$ give zero there. Other swaps see
disjoint neighborhoods when all runs are long.
The [full reverse-swap coefficient](OPPOSITE.md#allowing-every-central-spin-state)
is strictly positive on every nonzero image of an
allowed head, with $t=1/2,m=2\kappa$. Thus $W_2$
annihilates allowed XY. By Hermiticity its swap
from allowed YX must now land in wrong XY.

At a wall let $B$ be this last map in wrong
coordinates, of size two by two. For no contact
use the exterior sign of $X\otimes S$. The two
positive inverse forms on the middle pair are
$$
           G_b=((1+\kappa)I+X/2-b\kappa S)^{-1},
                      \qquad b=\pm1 ,
$$
by [eliminating the odd pair](../d4_speed_control_20261219/BETA.md#first-derivative-of-the-wall-return).
All other terms have zero joint coefficient here too,
so $B^\dagger(G_+-G_-)B=0$. The difference is
invertible by the inverse difference identity, since
$2\kappa S$ is invertible. Consequently $B$ has rank
at most one. In the nonzero case write $B=pv^\dagger$.
The two expectations are
$$
       \frac{1+\kappa-x/2+b\kappa(x+y)/\sqrt2}
            {\alpha+b\kappa/\sqrt2}.
$$
Their equality gives (34) and the common value $x+y$.
The whole interior swap return is therefore independent
of data, including off-diagonal wall entries.
## Off-diagonal blocks and sufficiency

We may now subtract the fixed-group returns of
$W_0,W_2$ in the long-run tests. They act only on
boundary labels there. The hypotheses of the
[one-site certificate](CANCEL.md) hold for $W_1$,
with $d=2\kappa$ after the transverse rotations.
Thus $W_1 P_0=D L P_0$ for a sum of site maps $L$,
and its entire self-return reduces to a direct bond.

For the remaining products the following arguments
also work with runs of length two.

* The cross term of $W_1$ with $W_j$, $j=0,2$,
  reduces to $P_0 L^\dagger W_jP_0$ and its adjoint,
  up to sign. This uses $P_0 W_j P_0=0$. Each active
  summand of $W_j$ creates a wrong pair. A site
  map disjoint from that pair leaves it wrong, so
  only maps on the same bond contribute. These
  cross terms are direct bonds.
* The images of $W_0P_0$ and $W_2P_0$ have disjoint
  group words even after applying $D^+$. The former
  words are regular and the latter have singletons.
* In the $W_2$ return only a reverse swap XY to
  YX can reach an allowed state. After $YYXX$ has
  become $YXYX$, the central bond is the only XY
  bond that can remove both central singletons.
  An adjacent swap in the other orientation would
  output a wrong pair. Thus only the original bond
  contributes.

This gives exactly the stated direct bond and
junction. Conversely take just $W=V+V^\dagger$
summed over bonds and $K=0$. Equation (34) removes
all data dependence on long runs. With one or two
contacts the [four-copy inversion](../d4_domain_reader_20261219/JUNCTION.md#reduction)
is unchanged except for replacing the two flip
coefficients by $\kappa$ and their total diagonal
cost by $2\kappa$. It uses only terminal operators
and the common wall matrix. This proves sufficiency
and the form on every pattern.

## Consequence for the two-channel recipe

Keep the other hypotheses of the standard
[second-channel calculation](SECOND.md), in
particular the path, pricing and absence of extra
bounded perturbations in that calculation. If
$\omega$ is the selected wall label and $\omega'$
the excited one, the matrices of joint coefficients
for the transitions to these two labels are both
multiples of the same real matrix $D_p$. The
multipliers are $\langle a|v\rangle\langle v|\omega\rangle$
for $a=\omega,\omega'$. Each resulting transfer
coefficient is the squared modulus of that multiplier
times $\det D_p$, since the return uses the adjoint.
Hence a signed difference of the two heat kernels
is impossible by this route. There is no assertion
about different weak perturbations or a change of
the high cost.

The common determinant itself can have either sign.
For example use $A_0=0$, $A_s=1+s/2$ for $s=\pm1$.
For $a=A_r,b=A_s$ with at least one contact the
inverse entry in $p$ is
$$
 \begin{aligned}
  u&=\kappa^2[(2\kappa+a)^{-1}+(2\kappa+b)^{-1}],\\
  h&=1+2\kappa+a+b-u,\quad f=u^2/(h^2-1/4),\\
  d_*&=1+2\kappa-u-fh,\qquad
  R(r,s)=\frac{d_*-(x+fy)/2}{d_*^2-(1+f^2)/4}.
 \end{aligned}
$$
Use $R(0,0)=x+y$ and the
[joint difference](../d4_domain_reader_20261219/JUNCTION.md#joint-response).
Substitute (34). The determinant is quadratic in
$x$. At $\kappa=1/10$ the leading coefficient and
discriminant are both negative, so the determinant
is strictly negative. At $1/4,1/2$ it is concave
and positive even at $x=\pm1$, hence positive for
every physical solution. All three lines meet the
Bloch disk, for instance at $x=1/2$ with the
corresponding $y$.
## Checks

Run `python3 general.py` here with NumPy, under one
second. The [script](general.py) checks the signs
using rational arithmetic and compares twelve
six-site inversions with the formula at $x=1/2$.
See also [the one-site verifier](CANCEL.md#reproduction)
and [the reverse-swap checks](OPPOSITE.md#allowing-every-central-spin-state).

Codex GPT-6, 2026-12-19. No independent review.
