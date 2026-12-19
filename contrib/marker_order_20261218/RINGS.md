# Finite-ring energies and marker order at fixed coupling

## Main result

**[Proved]** Take the literal
[six-state trimer](../d6_trimer_20261218/README.md) with even
$n\ge2$ and any fixed finite controls satisfying its strict
[spacing inequalities](../d6_trimer_20261218/SELECTION.md).
Put $b=n+3$, $\tau=h^2t^{20}$. There are $c,C,t_0,L_0>0$
depending only on the fixed controls such that
for $0<t<t_0$, $L\ge L_0$, the unrestricted ground energies
and thermodynamic density per physical site satisfy
$$
 \begin{array}{ll}
 |E_L-eL|\le C\tau t^3 & b\mid L,\\
 E_L-eL\ge c\tau & b\nmid L .
 \end{array}                                                     \tag{1}
$$
On compatible rings the local defect and localization hypotheses
of the [multiscale criterion](README.md) both hold for the physical
material indicator $M_j=1_{\{W,A,B,X\}}$ and $w=1110^n$. For any
sufficiently small fixed $\delta>0$, choose sufficiently large even
$R_0$ then sufficiently small $t_0$ and sufficiently large $L_0$.
All ground states have
$$
 \Pr(d_I\ge3\delta)\le C_\delta/|I|,
 \qquad |I|=2^jR_0\le L .                                       \tag{2}
$$
In any translation-invariant thermodynamic ground-state limit
of these rings the Bragg mass at $2\pi/b$ is at least
$$
   \left(\frac{|\sin(3\pi/b)|}{b\sin(\pi/b)}-3\delta\right)_+^2 .
$$
This is long-range order of the microscopic observable at
**fixed nonzero coupling**, with no restriction to a chosen
material count or a perfect mask. The data-spin infrared limit
remains open.

## Comparing lengths through clean bonds

Write $s_L=E_L-eL$. We first prove a uniform lower bound
$s_L\ge-C\tau t^3$ on all sufficiently long rings. Two operations
on clean bonds are useful. Use the rotated frame and the
[clean test and additivity proof](EXCISION.md).

* In any rotated ground state measure the projection onto a
  specified clean bond, or onto two specified disjoint clean
  neighbourhoods simultaneously, versus its complement. The
  average energy increase is at most $C\tau t^3$. The leading
  lifted $\mathcal C_t$ commutes exactly, the
  [local $\mathcal B_t$](LOCAL.md) is bounded on terms meeting
  these fixed windows, and only bounded walks in $H_0$ change
  indicators. The [carrier estimate](CARRIERS.md) bounds these
  walks and the remainder in both branches together by $Ct^{27}$.
  If the desired outcome has probability $p>0$, its normalized
  energy is at most $E_L+C\tau t^3/p$, since the complement has
  energy at least $E_L$.
* In the desired branch one can join or split at the tested
  bonds at additional cost at most $C\tau t^3/p$ per cut.
  The $H_0$ cut terms vanish against data on both sides.
  The lifted $\mathcal C_t$ is exactly additive. For the
  remaining terms use the cutting estimates of [LOCAL.md](LOCAL.md)
  and the conditional local carrier counts, bounded by the
  original counts divided by $p$. The estimate also holds for
  joining any number of independent copies with this conditioning
  at one bond per copy. The counts in a neighbourhood of radius
  $d$ at a join are bounded by $Ct^{27}(1+d)/p$ by summing
  the pieces in each copy, and there is no new adjacent pair.
  These are trial states for the rotated Hamiltonians of the
  new lengths. The rotations need not agree as unitaries of
  different rings.

When $s_L\le0$, there is a clean bond of probability bounded
below by a constant depending only on the controls. Indeed
(2) of [the excision proof](EXCISION.md), applied through the
[local expansion](LOCAL.md), gives
$$
 \tau c_0\langle\widehat D_{\rm err}\rangle
      \le E_L-\tau\epsilon_t L+C\tau t^3L\le C'\tau t^3 L .
$$
Here $H_0$ and the singleton term are nonnegative and the
remainder is bounded using the carrier estimate on the whole
ring. Every interval of $8b$ sites avoiding marked cells
contains a complete clean test. Thus averaging over positions
gives the claimed positive probability. Condition at such
a bond, then join $k$ copies into one ring. We obtain
$E_{kL}\le k(E_L+C\tau t^3)$. Divide by $k$ and let $k$ grow
at fixed $t,L$. This proves the lower bound also in the only
case that needed proof.

## A sequence with an inexpensive surface

For fixed $t$, the $s_L$ are bounded in absolute value by a
possibly $t$-dependent constant. Comparing $k$ copies of the
literal ring to one ring by changing the $k$ closing bonds gives
$|E_{kL}-kE_L|\le 2k\|h_{\rm bond}\|$, which suffices.
Let $s_*=\liminf_{N\to\infty}s_N$ over all lengths, and take
$N\to\infty$ along a sequence attaining the liminf. For every
fixed $Q$,
$$
 s_N-\min_{1\le r\le Q}s_{N-r}\le o_N(1).                         \tag{3}
$$
This is a one-sided estimate and suffices at fixed $t$.

Take $\delta$ small compared to $1/b^2$. On any length $R_0$
the event $d_I\ge\delta$ implies $P_I$ in the
[excision estimate](EXCISION.md). With $Q=R_0+2m$, (3) gives
a cost at least $c_1\tau$ for support on this event, choosing
$t$ sufficiently small after $R_0$ and then $N$ large enough.
Here $c_1>0$ can be fixed **before** $R_0$, since the coefficient
of total excess in that estimate is uniform. The other hypothesis
of the [criterion](README.md) holds by the [physical carrier
bound](CARRIERS.md) with bounded $\eta$. Thus we can choose
$R_0$ sufficiently large to prove (2) on this sequence. The
argument applies on intervals lifted to the line on any ring.

## Splitting off a prescribed compatible length

Fix any sufficiently large $L$ divisible by $b$. On the preceding
sequence use a translation-invariant ground state, obtained
by averaging if necessary. There is a probability $p\ge p_0>0$
independent of $L,t,N$ that a specified bond and the one $L$
sites later are both clean in the rotated frame, for $N$ large
enough depending on $L,t$.

To verify this, take a dyadic interval of size $R\ge 4L$
sufficiently large for the right hand side of (2) to be below
$1/4$, then take $N>2R$. On the good event at most $3\delta R$
material sites disagree with one periodic word. In that word
there is a clean cut every $b$ positions, also clean at distance
$L$. Keeping both test windows inside the interval leaves at
least $R/(2b)$ candidate pairs for large $R$. Each wrong site
spoils at most $C b$ pairs. Taking $\delta$ sufficiently small
leaves at least $R/(4b)$ successes. Average over locations and
use translation invariance. Conjugating the two-window test
costs $O_b(t^{10})$ in norm, independently of the separation,
so the lower bound persists in the rotated frame.

Condition at this pair and split the $N$-ring into $L$ and
$N-L$. The first two operations give
$$
     E_L+E_{N-L}\le E_N+C\tau t^3 .
$$
Take the liminf sequence at fixed $L,t$. Equation (3) with
$Q=L$ gives $s_L\le C\tau t^3$. Together with the repetition
bound this proves the compatible part of (1), uniformly in $L$.
In particular the comparison has not assumed that the best
surface occurs at compatible lengths.

## Excluding an inexpensive mismatch of periods

More generally, suppose $s_L\le c_2\tau$ for any sufficiently
large $L$. Since the shorter lengths in the excision estimate
obey $s_{L-r}\ge-C\tau t^3$, taking $c_2$ small enough gives
the same base cost $c_1\tau$ as before, decreasing $c_1$ once
if needed. Thus (2) holds for all such $L$, including the
compatible rings by what was just proved.

Choose a dyadic $R$ with $L/8<R\le L/4$ and cover the circle by
intervals of this length, with successive start spacings at most
$R/2$ and a bounded number of starts, for example equally spaced
up to rounding with $\lceil 3L/R\rceil$ starts. The union bound
in (2) gives positive probability that every interval in this
cover is within $3\delta$ of some translate. Lift the successive
intervals to the line, including a copy of the first shifted by
$L$. On each overlap of length at least $R/2$, the relative
distance of the two chosen translates is at most $12\delta$,
strictly below their separation if different. Hence they agree
all the way round. The last copy uses the first phase translated
by $L$. Primitivity forces $b\mid L$. This proves the remaining
part of (1). The [Fourier argument](README.md) gives the
asserted Bragg mass from (2).

## Scope and provenance

Codex (GPT-6), 2026-12-19. Analytic proof. The compatible surface
bound and incompatible cost concern ground energies of different
volumes. They do not by themselves imply a spectral gap for
changing the total material count at one volume, nor a Virasoro
charge. No independent review is claimed.
