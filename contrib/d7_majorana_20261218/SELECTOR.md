# Wall selection and a local expansion at fixed couplings

**[Proved]** Use [the seven-state bond](README.md) and the notation of
[the band proof](BAND.md), $M=n+2$, $b=M+1$, $g=t$, $\lambda=t^4$,
$\tau=\lambda^2g^2$. Fix all other controls first, $0<w\le1$,
$0<\xi\le1$, $0<\rho\le1$, $R>0$, $a=4$, finite $u$.
The choices below work on all sufficiently long compatible rings with
one sufficiently small fixed $t>0$, independently of length. There is
no restriction on the charge. The estimates use the local changes of
basis and cutting argument of the [eight-state proof](../d8_uniform_walls_20261207/MICRO.md).
Here the wall flip has unit modulus, the two carriers have different
geometries and we include a thermal comparison.

## A scalar certificate requiring only the target interval

For consecutive positive bulk lengths $m,l$ put

$$
 F(m,l)=\xi^2\langle X_{m-1},0|(H_m\boxplus B_l)^{-1}|X_{m-1},0\rangle
  +\langle m-1,A_0|(B_m\boxplus H_l)^{-1}|m-1,A_0\rangle ,
$$

where $\boxplus$ denotes a Kronecker sum. Set $F=0$ when either
length is zero. For $m\ge1$ put

$$
 f(m)=\frac{1+\rho(m-1)}{\rho[2+\rho(m-1)]},\quad f(0)=0.
$$

By positivity of the other leg one can bound each inverse by retaining
only $R J$ on its B leg. The endpoint formula in the band proof gives
$R F(m,l)\le f(m)+\xi^2 f(l)$. In the second term equality with
$f(m)$ after scaling is approached as $R\to\infty$ at fixed positive
lengths. For a direct bound use the trial vector
$J_m^{-1}|m-1\rangle\otimes |A_0\rangle$ in the quadratic variational
formula for the inverse of $(B_m\boxplus H_l)/R$. It gives at least
$f(m)-(2a/R)\|J_m^{-1}|m-1\rangle\|^2$. Thus the growing express
energy does not enter this error. No saturation is needed for the
first term. The inequalities at *all* lengths use no asymptotic
expansion. For $j\ge1$,
$f(j+1)-f(j)=1/[(2+\rho j)(2+\rho(j-1))]$. These increments are
strictly decreasing, including the first step from 0.

Define the following dimensionless quantities and set the coefficient $\nu$ accordingly.

$$
 \kappa=\tfrac{1+\xi^2}2[f(M+1)-f(M-1)],\quad
 d_*=\tfrac{1+\xi^2}2[2f(M)-f(M+1)-f(M-1)],
\quad
 e_*=(1+\xi^2)f(M)-RF(M,M),\qquad
 \nu=F(M,M)-\kappa b/R.
$$

Require $2e_*<d_*$. This holds by choosing $\xi>0$ small enough that $2\xi^2 f(M)<d_*$ and then $R$ sufficiently large and finite.
The band proof permits this last choice. On a ring with $s\ge3$ walls
let $m_j$ count the bulk sites following wall $j$, $N_0=\#\{j:m_j=0\}$
and $W=\sum_j|m_j-M|$. The scalar that will enter the comparison is

$$
 S=\big[2\lambda-(2a+2R)\lambda^2\big]N_0+
 \lambda^2\Big[\nu s-\sum_j F(m_{j-1},m_j)\Big].
$$

At the target $S_*=-\lambda^2\kappa L/R$. For every pattern

$$
 S-S_*\ge [2\lambda-(2a+2R)\lambda^2]N_0
       +\lambda^2 (d_*-2e_*)W/R.                                  \tag{1}
$$

Indeed $(1+\xi^2)[f(M)-f(m)]+\kappa(m-M)\ge d_*|m-M|$ by the
increment formula. In summing, keep each target-target pair's full
deficit $e_*$ and use zero as a lower bound for the remaining
deficits $f(m)+\xi^2 f(l)-RF(m,l)$. At most $2W$ pairs are then charged
$e_*$. In particular a finite number of defects incurs no extensive
error from the good bulk.

## The first two orders of the microscopic operator

Use cells consisting of one wall and all $m_i\ge0$ following bulk sites.
Write $N$ for the number of Q walls. The reference is
$H_0=\lambda^{-1}N+H_c=\sum h_i$. It includes the carrier energies,
walks, B penalties, switch and conversions. The B contact with the
**next** wall is the identity on that wall's internal space and belongs
to the interval alone. The common energy of P and Q is separate.
Each $h_i$ vanishes on $P_i$, the all-data subspace with a P wall,
and $h_i\ge\Delta(1-P_i)$ with $\Delta=1/2$ for $t\le1/2$.
For B with $j$ adjacent walls there are at most $2-j$ walks of
modulus $R$ against $a+2R-(1-\rho)Rj$. Each X has at most two
walks of modulus $R$ against $a+2R$. Each A has at most two walks of
modulus $w$ against $a$. Each head has at most one switch of modulus
one and at most one conversion of modulus $g$.
After the walks are charged, at least $a$ remains on the diagonal per head.
This reasoning applies to all head counts and lengths, including
the wall-free ring. The reference preserves $N$ and the head number
per cell.

Let $Z_i\le P_i$ pin both available endpoints to zero, and $d_i$ count
the occupied flanks on $P_i$, zero outside. A single site in an
interval of length one is counted twice. For length zero $Z_i=P_i$.
Put $q_i=1-P_i$, $p_i=P_i-Z_i$. Temporarily keep the weak data exchange
only on cells of length $M$, bounding its cost elsewhere by
$2|u|\tau\sum_{m_i\ne M}m_i\le2|u|b\tau W$.

For the wall flips put $c_j=|Q\rangle\langle P|_j C_j$ using the
two flank maps in [the band proof](BAND.md) and omitting unavailable
flanks. Let $c=\sum c_j$, $V=c+c^\dagger$, $S_1=c-c^\dagger$.
Conjugation by $\exp(\lambda S_1)$ gives, apart from wall energy
and weak exchange,

$$
 H_0+\lambda V_1+\lambda^2 V_2+O_{\rm loc}(\lambda^3),\quad
 V_1=[c,c^\dagger]+[S_1,H_c],\quad
 V_2=\tfrac13[S_1,[S_1,V]]+\tfrac12[S_1,[S_1,H_c]] .
$$

This follows from $[S_1,N]=-V$. The term involving $H_c$ at first
order changes $N$ by one. On all-data states the compression of $V_1$
is $-\sum C_j^\dagger C_j$ compressed to data, hence counts the
negative of the available zero flanks. Its off-block part from
$[c,c^\dagger]$ is the two-head source with no Q wall.
Cross-wall commutators in $[c,c^\dagger]$ annihilate the sector with
no Q walls. At second order the term with three wall flips cannot
compress back. The remaining direct compression is that of
$c^\dagger H_c c$. A single flip on data creates an X on the left or
an A on the right at an available zero flank. To return after one
carrier term the head must still be at the same flank in that species.
There is no X termination in this bond. The diagonal cost is $a+2R$
on the left and $a$ on the right. One-head states on opposite flanks
are in distinct cells for $s\ge3$. Consequently the direct compression
onto pinned data is $(2a+2R)(s-N_0)$. This is the origin of the
subtraction in the physical wall chemical potential.

For precision on the other second-order terms, if $T_X$ is a local
term on a labelled interval, let $P_X=\prod_{i\in X}P_i$,
$r_X$ the reduced inverse of $\sum_{i\in X}h_i$ off $P_X$,
$\mathcal L T_X=r_XT_XP_X-P_XT_Xr_X$ and $\mathcal D$ the
pinching for $P_X$. On each support
$[\mathcal L T_X,H_0]=-T_X+\mathcal D T_X$. Rotate successively
with generators $\lambda\mathcal L V_1$ and $\lambda^2\mathcal L W_2$,
where
$$
 W_2=V_2+\tfrac12[\mathcal L V_1,V_1+\mathcal D V_1]
                  +g^2 W_{\rm weak}.
$$
Here $\tau W_{\rm weak}$ is the retained exchange. The first
coefficient becomes $\mathcal D V_1$, the second $\mathcal D W_2$.
In the all-data block the commutator gives the usual negative
return with a reduced inverse, by multiplying its two off-diagonal
blocks. Extending the inverse support by extra vacuum factors
does not change it. Returns from $[S_1,H_c]$ cost $O(\lambda)$
in this coefficient because the inverse on $N\ge1$ has norm
at most $\lambda$. Mixed terms vanish by $N$. The remaining
returns must use the same wall since distinct walls touch different
unordered pairs of cells. At $g=0$ the pinned return is $-F(m,l)$.
Its correction at nonzero $g$ is uniformly $O(g^2)$ by the pair gap,
the vanishing odd terms and the conversion norm at most two.

Including the common $2\lambda$ wall shift, the first coefficient
is $2N_0+\sum d_i+\sum A_X$ with $A_X P_X=P_X A_X=0$.
Subtracting the incidence counts uses the original labels.
Finally rotate by an order-$\lambda$ generator within $P_X$ on
each support to remove mixing between $Z_X=\prod Z_i$ and
$P_X-Z_X$ at order two. Use the same $\mathcal L$ formula there,
with $Z_X$ and the inverse of $\sum_{i\in X} d_i$ on $P_X-Z_X$,
whose norm is at most one. This generator commutes with $H_0$
and its commutators with $A_X$ still annihilate the all-data block
of the union. Subtracting the scalar (1) leaves the exact transformed
operator, with wrong-length weak terms temporarily absent, in the form

$$
 K=\sum_i(h_i+\lambda d_i)+\lambda\sum A_X+
           \lambda^2\sum B_X+\sum E_X,
 \quad B_XZ_X=Z_X B_X=0,\quad
 \|E\|_{\rm loc}\le C(\lambda^3+\tau)=:\eta.                       \tag{2}
$$

Here and below the interaction norm is $\sup_i\sum_{X\ni i}\|T_X\|$.
The ranges and norms of $A,B$ are uniformly bounded. On target
intervals the data part of $E$ through order $t^{10}$ is precisely
$\tau$ times (1) of the band proof, up to scalars, extended by zero
off $Z_X$ on its supports. The rest has local norm
$O(\lambda^3+\lambda^2 g^4)=O(t^{12})$ by the even resolvent series.

These are convergent local bounds. Constants may depend on the
fixed controls, independently of the number and lengths of cells.
Keep each input wall edge and its adjacent cell labels even when
a flank is missing. Every commutator retains the union of its input
edges and cells. In particular cutting all terms labelled by one
edge removes any dependence through that junction. The first
commutator with $H_c$ has a bounded number of physical terms per
wall, though $\|h_i\|$ can diverge. The first commutators of later
generators with $H_0$ equal bounded terms by construction. For a
bounded seed and generators of range at most $r$, the local norm
of $j$ nested commutators is bounded by $(2r)^j(j+1)!$ times the
product of the input norms, by summing intersecting pairs with a
marked cell. The exponential series, also for finitely many successive
rotations, thus converges for small parameters with the indicated
Taylor tails. For $N/\lambda$ use the displayed first commutator
and start the tail one order later. These estimates also hold with
a fixed exponential weight on the number of cells, after decreasing
the coupling threshold. This proves (2) on the full finite ring,
retaining the mixed blocks in the tail.

## Cutting and thermal comparison

Let $\mathcal F_T(K)$ denote the free energy at temperature $T\ge0$,
with $T=0$ interpreted as the ground energy. In (2) drop any
subset of edge-crossing terms, keeping the reference and pins.
In an exact minimizing state write
$y_i=\Delta\langle q_i\rangle+\lambda\langle p_i\rangle$.
Replace the complement of $Z_i$ by a fixed pinned state, preserving
the $Z_i$ diagonal block and every exterior marginal. This drops the
one-cell energy by at least $y_i$, with entropy loss at most twice
the log dimension of the cell by subadditivity and the triangle
inequality for entropy. The expectations of $A_X,B_X$ before and
after are bounded in absolute value by their norms times
$\sum_{j\in X}\langle q_j\rangle$ and
$\sum_{j\in X}\langle p_j+q_j\rangle$, respectively. Thus for a
fixed range $r$ and constant $C_1$,

$$
 y_i\le 2\eta+2T(m_i+1)\log 7+C_1\lambda\sum_{|i-j|\le r} y_j .
$$

The last nonnegative matrix has both row and column sums below
$1/2$ for small enough $t$. Iteration bounds $y$ by a uniform
$O(\eta+Tb)$ plus a nonnegative vector of sum $O(TW)$, since
$\sum(m_i-M)_+\le W$. For any $d$ cut edges, the variational
principle in the full and cut minimizing states now bounds the
change of free energy by $O(d(\eta+Tb)+TW)$. Indeed only boundedly
many $A,B$ terms per edge can cross, each local $y_i$ enters their
estimate with bounded multiplicity, and the discarded tail norm
is at most $d\eta$. On any component the energy lies between
$\pm\eta$ times its cell count **at the bottom**, since the
negative bounds on $A,B$ are absorbed by the reference and a
pinned product is an upper trial. At $T>0$ the additional possible
loss is at most $T\log 7$ times its physical length.

Cut around every wrong cell. There are at most $W$ of these and
at most $W$ intervening runs of target cells. The wrong singletons
have total physical length at most $(b+1)W$ and divisible by $b$.
Indeed each such cell has length $b+(m_i-M)\le(b+1)|m_i-M|$.
The extra site matters for a cell of bulk length $M+1$.
Build a target ring with the same cut good runs and enough isolated
target cells to fill that length. All terms on the cut good runs
agree exactly, since the inverse and commutator labels used only
their own cells and edges. Subtracting the two free energies cancels
these runs. Both sets of cuts and both sets of singletons cost
$O((\eta+T)W)$ in total, with fixed $M$. Restoring the omitted weak
terms and using (1), for sufficiently small fixed $t$ we obtain

$$
 \mathcal F_T(H_{\boldsymbol m})-\mathcal F_T(H_*)
 \ge [c\lambda^2-C_2T]W,\qquad c=(d_*-2e_*)/(2R)>0 .              \tag{3}
$$

For $s=0,1,2$ the same upper wall rotation, or a direct square,
bounds the energy below by $-C_3\lambda s-2|u|\tau L$.
For example the square uses $\lambda^{-1}Q_j+c_j+c_j^\dagger
\ge-\lambda C_j^\dagger C_j$ with $Q_j$ here the excited-wall
projector. On target rings the energy is at most
$-\lambda^2\kappa L/R+O(\eta L)$ by (2).
Thus the few-wall sectors have a positive extensive gap at fixed
small $t$ for sufficiently large $L$, even allowing entropy
$TL\log7$ at sufficiently low temperature. This proves exact
ground-sector selection and a positive sector gap. It proves no
gap within a selected sector.

For the pressure, the polynomially many few-wall sectors are then
negligible. In (3) mark the physical sites in wrong cells. Their
count $D'\le (b+1)W$. For $D'>0$ there are at most
$\binom L{D'}2^{D'}$ masks, because unmarked runs must tile from
their beginning by target cells and the marked sites need only
a wall indicator. The all-good masks number $b$. For
$0<T<c\lambda^2/(2C_2)$, the ratio of full to one selected
partition function is bounded above by
$b+(1+2e^{-c\lambda^2/(2(b+1)T)})^L-1$ plus the negligible few-wall term.
For a bound uniform in the simultaneous limit of low temperature,
weak coupling and large length, see the
[few-wall estimate](../d7_scaling_20261218/README.md).
Consequently the excess log partition function per physical site
vanishes exponentially as $T\downarrow0$ after the thermodynamic
limit. Boundary terms are bounded at fixed couplings, so both
thermodynamic limits exist. This transfers any thermal coefficient
from one selected sector. Its value still requires the interacting
infrared analysis.
