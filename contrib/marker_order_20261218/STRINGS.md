# Uniform material statistics at arbitrary separation

## Result

**[Proved]** Under the [six-state spacing hypotheses](RINGS.md)
take small fixed $t>0$ and large compatible rings. Use any
translation-invariant ground state. Compare the joint distribution
of the numbers of material letters on any $k$ intervals with that
for one **common uniformly random translate** of $1110^n$ repeated.
In total variation the difference is at most
$$
                              C k t^6 .                          \tag{1}
$$
Intervals may overlap or have arbitrary lengths and separations.
In particular on **any** interval of length $b\ell$ the measured
count is exactly $3\ell$ with probability at least $1-Ct^6$.
The bound applies also in translation-invariant limits of the
stated states. It controls probabilities, and by itself gives
no bound on the second moment of a count error of unbounded size.

For a single site, write $M_j=1_{\{W,A,B,X\}}$. At all separations
the two-point expectation is the classical period average up to
$O(t^6)$. Thus on the infinite chain the Bragg weights at
$2\pi h/b$ are
$$
             \left|b^{-1}\sum_{j=0}^{b-1}
                         e^{2\pi i h j/b}w_j\right|^2+O(t^6)
$$
and the total remaining mass is $O(t^6)$. This uses the squared
Fourier average as in [the criterion](README.md), then the fact
that the ideal weights sum to the total mass $3/b$, the exact
mean by the [material plateau](CHARGE.md).

## Heights in the rotated frame

Use the cumulative bond heights and distance of
[the material proof](CHARGE.md), now on the rotated chain.
The rotation commutes with translation and total material.
Choose $\delta,R_0$ as there. The cost on support of
$d_I^{\rm ht}\ge\delta$ at $R_0$ is still at least $c\tau$.
Indeed the rotated word then fails to be periodic on the
interior sites, and conjugating this local failure projector
back costs at most $C R_0 t^{10}$ in norm. The
[excision](EXCISION.md) and [surface estimates](RINGS.md)
apply to that physical probability.

The bound for the overlapping partitions in this frame is
$C(B/R)^2(E+\tau R)$, where $B/R$ is the variation per changed
height, $E$ is total excess and $R$ is the size of the interval.
To see it, use (2) of [the local expansion](LOCAL.md). The
$H_0$ walks cost at most $C(B/R)^2(E+t^{27}R)$ by the
[rotated carrier estimate](CARRIERS.md). The remainder obeys
the same bound by the argument for [parity strings](PARITY.md),
fixing exterior and total material in a term instead of exterior
and parity. Each labelled term preserves material on its
support. This follows from the emission and inverse construction,
or one can average each piece over total material rotations,
which preserves all the local count estimates. The singleton
term commutes. The other lifted neutral interactions have bounded
exponential norm in units of $\tau$. Changes on $r$ consecutive
sites at fixed total count affect at most $r$ heights modulo a
common shift. Squaring the variation costs only the summable
factor $r^2$ in the commutator bound. This proves the stated
estimate. The [multiscale argument](README.md) now gives a
uniform cost $c'\tau$ for support on $d_I^{\rm ht}\ge2\delta$
at all dyadic scales.

## An improved ground-state localization error

In a translation-invariant rotated ground state the
[pressure proof](../d6_pressure_20261218/README.md) bounds
the probability that a fixed window of $2b+1$ material indicators
fails to match a phase by $Ct^6$. Indeed a window containing a
carrier is already counted there. Consequently an interval of
length $r$ fails to match with probability at most $C(r+1)t^6$.
Success on consecutive windows forces equal phases on the
overlaps. For an interval wrapping the ring this uses compatibility.

We claim the absolute double commutator cost in this state for
the final sine and cosine partition on $I$ is bounded by
$$
                         C_\delta\tau t^6/R .                     \tag{2}
$$
The walks and remainder already satisfy this since $t^{27}=
O(\tau t^7)$. Consider the two neutral terms after applying the
[material-preserving channel](LOCAL.md) to the state. This
intertwines the diagonal multipliers, including both factors
in double commutators.

* In $\mathcal A_t$ only the escaped dimers matter. The state
  has exactly $3L/b\ge6$ markers after the channel, so the
  mixed returns vanish and the triple return preserves every
  indicator. Expand $S_2^\dagger K_0(t)^{-1}S_2$ by the local
  geometric series in [LOCAL.md](LOCAL.md). At both ends each
  piece requires an isolated dimer at a designated position.
  For an emission anchor and range $r$ there are $O(1+r)$
  possible sinks. Such dimers have probability $O(t^6)$ at
  either end, since they force a failed local test. The double
  commutator retains both endpoint projectors and has norm at
  most $C_\delta(1+r)^2 e^{-a r}/R^2$ per piece by subtracting
  a reference value at fixed exterior and local count. Cauchy–Schwarz with the two dimer projections supplies $O(t^6)$.
* For $t^3\mathcal B_t$ separate the terms through order $t^5$
  in units of $\tau$ by the
  [neutral expansion](../d6_pressure_20261218/COMPARISON.md).
  These are the one-turn, corrected source and data terms there,
  Taylor expanded to this order. Each has exponentially local
  pieces by the same inverse series. The insertions $D_0,D_1,Y_1$
  are bounded finite moves at the heads. On **any** matrix element
  the emission, bounded source corrections, at most one turn or
  bridge insertion, and absorption can change only a bounded
  number of marker indicators in total. Between those moves
  $K_0$ and its conversion derivatives preserve all W positions.
  Thus no such piece connects distinct perfect translates on a
  sufficiently large ring, even for paths circling the ring.
  The remaining interaction has bounded exponential norm after
  extracting $t^6$, by the Taylor subtraction in [LOCAL.md](LOCAL.md)
  through degree $25$ in the unscaled energy. It needs no
  probability gain.
* For each of the pieces of orders three through five on an
  interval of size $r$, add $b$ sites on either side to its
  test window, stopping at the whole ring. Two words matching
  translates on the enlarged window and agreeing on the exterior
  of the piece must have the same indicators there if connected
  by the piece. An unchanged period determines the phase, or
  use the full-ring observation just proved. Thus the double
  commutator compressed to this good window vanishes. In its
  expectation use at least one failed-window projector and
  the same norm bound. Cauchy–Schwarz supplies an extra
  $C\sqrt{1+r}\,t^3$ multiplying the existing $O(t^3)$.

Summing over the $O(R+r+1)$ anchors whose ranges can affect
the interval, with polynomial range factors absorbed into the
exponent, proves (2). The final localized vector has compressed
cost at least $c'\tau$ times its squared norm and the initial
excess is zero. Consequently
$$
                \Pr(d_I^{\rm ht}\ge3\delta)\le C_\delta t^6/R .   \tag{3}
$$

## Comparing actual counts

For the two endpoints of each interval, and a reference bond,
use nested dyadic intervals centered at those bonds and a common
bounded cover of the ring as in [the string proof](PARITY.md).
The heights have zero winding by the [plateau](CHARGE.md), so
one global lift works everywhere. By (3) all the majority
templates agree except with probability $C k t^6$, by the
summable error at the nested scales. Require also that each
base interval is exactly periodic on its interior. The extra
failure probability is at most $C k R_0 t^6=O(k t^6)$. Every
specified bond height now agrees exactly with the common
template there, by uniqueness at the base. Taking endpoint
differences gives exactly the interval counts for that one
phase. The reference phase has the uniform distribution up
to $O(t^6)$. Indeed at a fixed site a complete period of
indicators identifies a unique phase except on the local
failure event. Shifting this window by one advances its word
cyclically except with probability $O(t^6)$, and translation
invariance equates the two window distributions. This proves
(1) in the rotated frame.

For any event in the joint count distribution the physical
and rotated projectors differ under conjugation by at most
$C k t^{10}$ in norm. Only generator terms reaching at least
one of the $2k$ endpoints can fail to commute, by conservation
of material on each support. Taking the supremum over events
gives (1) in the physical state.

## Provenance

Codex (GPT-6), 2026-12-19. Analytic proof. This is a joint
distribution estimate for measurements of material indicators.
The state of the data spins is unrestricted.
