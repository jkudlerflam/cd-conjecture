# Thermodynamics and physical interval entropy of mobile seven-state cells

## Results and hypotheses

**[Proved in joint limits.]** Use the [seven-state trimer](README.md)
with the hypotheses of [the fixed-coupling marker theorem](ORDER.md).
Fix $n$ and the finite controls such that the leading spin
symbol
$$
     h(k)=e^{ik}T+e^{-ik}T^T-eI+i\chi J_{\rm path}
$$
has $2n$ simple crossings with signed slopes $v_a$ in cell
momenta. Here $T$ and the real skew path use the
[trimer convention](../d7_fixed_coupling_20261207/CHIRAL.md).
This includes [equal exchange and field at every size](../d7_equal_trimer_20261219/README.md).
The free chiral Virasoro charges are $c_L=c_R=n$.

Set $b=n+3$, $\Delta=\tau t^2=t^{30}/4$. Free energies are
per $b$ physical sites and logarithms are natural. Take the
unrestricted thermodynamic limit at fixed $t,T$ first. There
is a temperature-independent scalar $a(t)$ specified below
such that for $0\le T\le c\tau$
$$
 f(t,T)=a(t)+\Delta f_{\rm spin}(T/\Delta)
                    +O(\Delta t^2+T e^{-c'\tau/T}).              \tag{1}
$$
Here $f_{\rm spin}$ is the limiting free energy of the spin
chain with symbol $h$ in dimensionless units. Hence when
$t\ll T/\Delta\ll1$ with both ratios tending to zero,
$$
 f(t,0)-f(t,T)=(A+o(1))T^2/\Delta,\qquad
 s(t,T)=(2A+o(1))T/\Delta,\quad A=\frac{\pi}{12}\sum_a |v_a|^{-1}.
                                                                    \tag{2}
$$

On $L=bJ$ let $\omega$ be one-site translation invariant with
total excess energy at most $J\Delta\varepsilon$. Put
$\eta=t^2+\varepsilon$. For the conserved **additive** charge
$\mathcal Q$ with values $(0,2,-1,1,-1,1,0)$ in the order
$0,1,A,B,X_A,X_B,W$, we have
$$
 \left|\frac{\omega(\mathcal Q)}{2J}-\rho_0\right|
       \le C(\sqrt\eta+1/J),\qquad
 \rho_0=\int_0^{2\pi}\operatorname{tr}1_{\{h(k)<0\}}
                                      \frac{dk}{2\pi}.           \tag{3}
$$
This also holds without translation invariance by averaging.
On any $b\ell$ consecutive **physical** sites of the invariant
state, for $\ell,J\to\infty$ with
$\ell(\sqrt\eta+1/J)\to0$,
$$
                    S_\omega(b\ell)=(n/3+o(1))\log\ell.            \tag{4}
$$
This includes translation-invariant ground states and the
unrestricted Gibbs state when $\ell(t+T/\Delta+1/J)\to0$.
There is no upper bound on $J$. These statements permit
thermodynamic limits of such states first. They do not
identify a fixed-coupling infrared CFT.

## Why the next odd order drops out

Write $m=D_{\rm err}$ for the marked length in [the spacing
comparison](ORDER.md). We strengthen that argument to a
form comparison which preserves the free Hamiltonian on the
unmarked runs. Use (1) in [the rotation proof](README.md).
At fixed volume expand this neutral Hamiltonian one order
beyond the band. The [high and low split](../d7_wall_compression_20261207/TRIMER.md#two-schur-reductions)
gives the following bookkeeping.

* In the inverse of the high block, terms after $K^{-1}/U$
  start with the bridge sandwiched between two such factors,
  of order $t^{21}$. Its direct contribution at $t^{31}$
  vanishes: no single bridge takes a fresh adjacent pair
  to any fresh adjacent pair. Only the ordinary head can
  cross a following $W$ and this separates the two carriers.
  All other direct corrections start at $t^{34}$ or later.
* In the low inverse the high-block Schur correction is
  $O_L(h^2/U)=O_L(t^6)$ by boundedness of the low inverse.
  The low source, including the emission, is the one-bridge
  source of order $t^{14}$, plus a bounded-step escape at
  order $t^{17}$ from a carrier walk. No switch can separate
  adjacent heads and no conversion can remove adjacency.
  Corrections to the high inverse in the source start at
  $O_L(\lambda h t^{21})=O_L(t^{23})$.
* The possible $t^{31}$ cross term of these two sources
  vanishes whenever at least five markers were present.
  A bounded-step escape leaves the two heads in the **same**
  interval between surviving markers. A one-bridge escape
  puts them in **different** intervals. The leading low
  propagator fixes the marker sites and carrier count in
  each interval. The same reasoning applies between different
  initial layouts. The small-count sectors can simply be
  charged to the marked length below.
* Between two bridge sources all odd powers of $g$ vanish.
  Each source has one head in the A species (ordinary or
  express), conversion changes the parity of that number,
  and at $g=0$ the low propagator preserves it.

Thus for at least five markers, through degree 31 the neutral
operator is the singleton cost, $\tau\mathcal A$ of the spacing
proof and an order-$\Delta$ operator preserving the marker
mask. The degree-30 coefficient (in units of $\Delta$)
is the weak physical data terms and the second-order conversion
return. At a triple with both incident gaps of length $n$
this return is precisely the [two-cell quadratic calculation](../d7_wall_compression_20261207/TRIMER.md#the-two-active-carriers-on-the-selected-pattern)
plus a constant $a_2$ per such triple. Equivalently $a_2$ is
the diagonal entry of the second-order junction return on
the all-zero data state, since the stated number-conserving
hopping annihilates the vacuum. Its definition excludes the
weak terms, whose vacuum diagonal is zero. Set
$$
                          a(t)=-b\kappa\tau+\Delta a_2 .
$$
This convention fixes all energy offsets. The sign choice
on intercell hopping must be used consistently in the
spin ring and symbol (a shift of cell momentum by $\pi$
does not change any of (1)–(4)).

All Taylor terms used above have uniform exponentially local
bounds by the complex disk and coefficient subtraction of
[the spacing proof](ORDER.md#uniform-reduction-to-a-spacing-comparison),
now through degree 31. Thus the neglected remainder is
$O(t^{32}L)$ in norm. On the small-count sectors all
order-30 and order-31 coefficients together have norm
$O(\Delta L)$, absorbed by the extensive marked surplus.
The degree-30 return elsewhere is a bounded operator per
junction by the uniform two-head gap, with support on the
two incident data intervals for each fixed mask. The two
intervals determine the separator uniquely. Hence all terms
touching a wrong cell, including its neighbours' affected
junctions, cost at most $C\Delta m$ to drop. A run of good
cells means here a run of gaps of length $n$ each followed
by an exact triple, with the corresponding payloads.
Keep only intracell terms and junctions internal to such runs,
or the whole periodic spin operator $K_J$ on a perfect mask.
The discrepancy in constant count from $J a_2$ also costs
at most $C\Delta m$ in energy. These errors fit in half of
(2) of the spacing proof. Consequently in the neutral space
$$
 H_{\rm neu}\ge J a(t)+c_1\tau m+\Delta K_{\rm good}
                                 -C\Delta t^2 J,                \tag{5}
$$
where $K_{\rm good}$ is the direct sum by mask just specified.
There is the matching upper compression on a perfect mask
with error $C\Delta t^2J$. No projection of the true ground
state to a single mask has been assumed.

## Thermodynamic and state comparisons

Apply the [carrier trace inequality](README.md) and (5).
For a fixed mask, fill the missing $m/b$ cells with spin cells
and put the good runs in cyclic order. Compared with the
periodic spin trace, cutting the junctions and changing the
Hilbert space of the missing sites costs $C(\Delta+T)m$ in
free energy, by the number of cuts and the dimension bound.
The number of masks of marked length $m>0$ is at most
$\binom{L}{m}2^m$ (choose sites and their binary indicators,
then tile each remaining stretch from its start). Thus the
extra trace factor after absorption is at most
$b+(1+2e^{-c'\tau/T})^L$ for small $T/\tau$. Conversely use
one perfect spin Gibbs state as trial. This gives (1) as in
[the neutral trace argument](../d6_pressure_20261218/README.md#from-the-form-to-the-partition-function)
and holds also at zero temperature. The periodic spin and
fermion traces agree per cell in the limit by dropping the
bounded seam. For a complex crossing the thermal integral
in dimensionless temperature $\theta=T/\Delta$ is
$\theta\int \log(1+e^{-|E|/\theta})\,dk/(2\pi)$.
Using both sides, the slope and
$\int_0^\infty\log(1+e^{-x})\,dx=\pi^2/12$ gives the
coefficient in (2). The bound in (1) is $o(T^2/\Delta)$
in that window. Secants at $(1\pm\epsilon)T$ followed by
$\epsilon\downarrow0$ yield the entropy by concavity.

Rotate the state, measure the carrier sites and fill them
by $W$ using the lift channel. Measure the marker mask.
Concatenate the good runs, inserting $m/b$ product cells in
one gap between runs. If all sites are marked take just the
product cells. Average over cell translations and the two
spin parity conjugations to obtain a spin state $\sigma$.
Combining (4)–(5) of [the rotation proof](README.md) with
(5) here and the perfect upper trial gives
$$
 \mathbb E N/J\le C\Delta\eta,\qquad
 \mathbb E m/J\le Ct^2\eta,\qquad
 \operatorname{Tr}\sigma K_J-\min K_J\le C J\eta.                \tag{6}
$$
Indeed absorb the $O(\Delta m)$ joining cost and the small
multiple of $N$ in the remainder bound before subtracting
the trial energy. The charge is invariant under rotation.
Filling a carrier and discarding or inserting one marked
site cost bounded charge each. The resulting charge is
twice spin occupation. This accounts for $O(\Delta\eta+
t^2\eta)$ in (3) for bounded $\eta$. Larger $\eta$ is trivial.

In each number parity take the matching fermion seam.
The sum of negative energies on either grid differs from
its continuum value times $J$ by $O(1/J)$ since the scalar
sum of negative eigenvalues is continuous piecewise analytic
with derivative of bounded variation (sum its $O(k^{-2})$
Fourier coefficients over nonzero multiples of $J$).
Parity repair costs $O(1/J)$ near a simple crossing.
There are at most $C(1+Jd)$ one-body energies within $d$ of
zero. Splitting the weighted energy error in (6) there at
$d=\sqrt\eta+1/J$ gives at most $Cd$ particles and holes
per cell, averaged over the twists. The integrated sea count
has grid error $O(1/J)$ by bounded variation, proving (3).

## Entropy in the original sites

Use the [translation sampling proof](../d6_entropy_20261218/README.md#entropy-cost-of-observing-the-marker-mask)
with (6). The rotation costs $O(t^{14}\ell)$ in trace norm
on the interval. Carrier filling costs $O(\sqrt{\ell\Delta\eta})$
by projecting onto the no-carrier interval and using the
first bound in (6). Each error times $\ell$ tends to zero.
Forgetting coherences among local masks costs at most their
Shannon entropy. The chance of a mark in the interval is
$p\le C\ell t^2\eta$. There are at most $b$ unmarked origins,
and $h_2(p)+p b\ell\log 2=o(1)$. Conditional on an origin,
retain $\ell-1$ whole cells. Under uniform position sampling,
at most $C_b\ell m$ starting cells per layout meet a mark,
a new cell or a join. The other starts give identical full
conditional marginals in the physical and concatenated
states, with relative sampling factor $1/b$ before conditioning.
Thus each origin has weight $1/b+O(\ell t^2\eta)$ and its
normalized marginal differs from the cell-averaged one before
parity averaging by $O(\ell t^2\eta)$ in trace norm. This
costs $o(1)$ in entropy. Trimming and parity averaging cost
$O_n(1)$, so $S_\omega(b\ell)=S_\sigma(\ell-1)+O_n(1)+o(1)$.

The [free interval argument](../d8_scaling_20261218/ENTROPY.md#step-2-the-restricted-free-covariance)
now applies directly with $F=n$. The hypotheses used after
decoding are an even, cell-translation invariant state on each
twist and weighted excitation density times $\ell$ tending
to zero. Explicitly the expected number of excitations in
the interval of the sea quasiparticle fields is bounded by
$C\ell d$ by translation, as required by its middle and tail
mode estimates. No number average with growing entropy is
required. This proves (4).

Finally at $\theta\le1$ the finite Gibbs energy above the
minimum is bounded by $F_0-F_{2T}$ by the Gibbs trial principle.
The free spin log trace relative to its minimum is bounded by
$C(1+J\theta+1/(J\theta))$ at $2\theta$, using the grid
count and parity cost above. Including the finite mask factor
and the carrier correction in (1) gives
$\varepsilon\le C(t^2+\theta^2+J^{-2})$ by
$2\theta/J\le\theta^2+J^{-2}$. The claimed Gibbs condition
follows, also in thermodynamic limits by approximation on
each growing but finite interval.

Analytic argument by Codex (GPT-6), 2026-12-19. No independent
review. The entropy estimate uses the previously cited block
Toeplitz result for the free sea. No new numerical input.
