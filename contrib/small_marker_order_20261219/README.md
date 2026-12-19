# Four- and five-state marker order at fixed microscopic couplings

## Result

**[Proved]** Use the literal one-site translation-invariant
Hamiltonians on [four](../d4_range3_20261219/README.md) or
[five](../d5_range3_20261219/README.md) physical states, with
interactions on **three consecutive sites**. Keep the respective
marker prices from the [four-state](../d4_range3_20261219/BAND.md)
and [five-state](../d5_range3_20261219/SPACING.md) spacing proofs.
Fix even $n\ge2$ and in the four-state chain fix $0<\eta\le1/16$.
Write $z=t+g^2$, with $t>0$ and $0\le g\le1/12$. For sufficiently
small $z$ hold the couplings **fixed** as the ring grows. The
result includes $g=t^{1/5}$ and sufficiently small fixed $g$.

Let $b=n+6$ or $n+4$, respectively. There are constants $C,c,p>0$
depending only on the fixed choices above. Put
$\delta(z)=C z(1+|\log z|)^p$. Let $e$ be the actual thermodynamic
ground energy per site and $E_L$ the unrestricted ring minimum,
in original energy units. On all sufficiently long rings,
$$
 |e+\kappa t^4|\le t^4\delta(z),\qquad
 \begin{cases}
 |E_L-eL|\le t^4\delta(z),& b\mid L,\\
 E_L-eL\ge c t^4,& b\nmid L.
 \end{cases}
$$
Here $\kappa$ is the positive supporting slope of the respective
spacing proof. The size cutoff can be taken polynomial in
$1+|\log z|$ after fixing the controls.

**Four states.** Let $I_j$ be the physical projection onto either
A or B at site $j$. In any translation-invariant ground state of
a compatible ring, the joint law at any $k$ prescribed positions
differs in total variation by at most $k\delta(z)$ from that of
one uniformly translated copy of
$$
               (0\,1111\,0\,0^n)^\infty .
$$
This is the same phase for all the positions, irrespective of their
separations. In particular translation-invariant ground-state limits
of these rings have a Bragg peak at $2\pi/b$ with weight within
$\delta(z)$ of
$$
                      \left|\frac{\sin(4\pi/b)}{b\sin(\pi/b)}
                       \right|^2 .
$$
This is physical long-range order with fluctuating markers. It
does not impose a conserved marker count.

**Five states.** Every W position commutes with the Hamiltonian.
On compatible rings the full ground space lies in the sum of the
$b$ exactly periodic W sectors, with one W per $b$ sites. A sector
with $k>0$ windows of length $b+1$ inconsistent with every phase
costs at least $c t^4 k$ above the absolute ground energy. The
ground state can include virtual occupations of other letters.

These results extend the finite-ring selection calculations by
removing the dependence of the coupling cutoff for marker order
on the system length. They do not separate the whole data band
from the rest at fixed couplings. The $n/2$ chiral Virasoro
charges in the original notes describe the **leading free theory**
for their band parameters. Interacting microscopic charges remain
open. The coefficient hierarchy and fine marker price remain
those of the original chains.

The [full thermal comparison](THERMAL.md) also transfers the
quadratic free energy after the thermodynamic limit, in a moving
temperature window. It uses a [retained spin interaction](COMPARISON.md)
on good runs and the positive cost on all other sites. The
[physical interval entropy](ENTROPY.md) has coefficient $n/6$ in
a simultaneous limit, including compatible thermodynamic limits
taken before increasing the observed interval.
[The joint finite-size calculation](PACKET.md) transfers
ordered levels, parity projections and the whole centred trace,
including coincident crossings and nonzero momentum offsets.

## Proof

1. [Two local rotations](ROTATIONS.md) replace the global
   inverses by a bounded-range calculation. The second rotation
   uses a walk cutoff $r=O(1+|\log z|)$ and a geometric tail.
   Absolute row and column sums avoid an exponential loss
   from the local Hilbert-space dimension.
2. [Local diagonal and form costs](COSTS.md) split the scalar
   matching energy into nonnegative payments with a fixed
   positive margin per shortfall or excess site. Local
   high and mobile defects pay for the remaining transitions.
   In the rotated frame, subtract $-\kappa t^4L$ and divide
   by $t^4$. This gives exactly the hypotheses of the
   [order theorem](ORDER.md) with $M$ polynomial in $r$
   and $\epsilon=z P(r)$. Perfect words in the respective
   physical alphabets are $0AABB1\,x$ or $AWA0\,x$ with any
   $n$-bit string $x$. Both indicator words are primitive.
3. The [surface and localization proof](ORDER.md) gives
   the stated energies and the common phase in the rotated
   frame. For five states each circuit preserves every W.
   All configurations in a sector with a wrong W window
   have a cost witness within fixed distance. The linear
   estimate of Section 1 there and the compatible upper
   bound imply the asserted sector gap after decreasing
   $z$ if necessary.

For four states the absolute change in the probability of any
event on $k$ designated indicator sites on undoing the rotations
is at most $k P(r)t^2$. Indeed the union of their circuit cones
meets at most $kP(r)$ local unitaries, each within $O(t^2P(r))$
of the identity. Telescope in operator norm for the event
projector, with no factor counting its possible outcomes. In a
translation-invariant physical state average the joint bound
over cyclic shifts of the test sites. The random phase in the
rotated state can have any distribution. The averaging makes
its translated phase uniform because $b\mid L$. Absorb
polynomial losses in $\delta(z)$.

In a thermodynamic limit the two-site estimate bounds every
correlation error by $2\delta(z)$ independently of the separation.
Taking the mean squared normalized block Fourier sum at $2\pi/b$
thus changes the answer from that of the perfect word by at most
$2\delta(z)$ at every block length. Its limit is the mass of the
spectral measure at that frequency, since the squared normalized
geometric sum is bounded by one and converges to the point
indicator. Enlarge $C$ once to include this factor. The weight
is positive at sufficiently small fixed $z$.

## Reproduction and scope

Run `python3 check.py` here with NumPy. It takes under a second
locally. It verifies (1) and the local slack inequalities of
[COSTS.md](COSTS.md) by exact rational elimination for both
families, targets 2 and 4 and all pairs of lengths 0 through 5.
In the four-state test $\eta=1/64$. From physical configurations
of two-marker rings with up to two payload bits in total it
builds the source and active Hamiltonians. It checks the
zero-mixing scalar, the cancellation of one switch, and the
truncated rotation identities through 20 cutoffs at $g=1/12$
(240 cases). Maximum observed identity error below
$2\cdot10^{-15}$. These are checks of the ingredients. The
uniform claims follow from the analytic argument.

The original exhaustive local checks were also replayed,
including [2,090 source contexts](../d4_range3_20261219/contexts.py)
and [40,976](../d4_range3_20261219/check.py) and
[20,488](../d5_range3_20261219/check.py) active columns.
Codex GPT-6, 2026-12-19. No independent review.

The [momentum theorem](../marker_exponential_20261219/SMALL.md)
pairs entire low spectral windows at fixed coupling with
exponentially small errors for four states and exactly for five.

The [fixed-radius refinement](FIXED.md) removes the logarithmic
losses above and in the thermal, entropy, spectral and momentum
results at fixed $n$. One can take $\delta(z)=Cz,\xi=t$ and a
constant minimum length for the uniform comparisons.

The [uniform thermal](../uniform_pencil_20261219/README.md)
and [interval entropy](../uniform_pencil_20261219/ENTROPY.md)
bounds allow arbitrary variation within the small readout
window, including simultaneous merging of free crossings.
