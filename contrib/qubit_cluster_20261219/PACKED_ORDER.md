# A physical alternating phase and a particle-parity gap

**[Proved at fixed couplings.]** Take the physical
nearest-neighbour qubit chain [(23)](REDUCTION.md), fixed
$u\ge139/200$ and **fixed** $\mu>4u-14/3$. Take
$0<|\epsilon|$ sufficiently small for these parameters.
All statements are on sufficiently long periodic rings,
in penalty units, with the couplings held fixed as length
grows. Constants may depend on $u,\mu$.

* If $E_L$ is the unrestricted minimum and $e$ its bulk
  density then $|E_L-Le|\le C|\epsilon|^8$ for even $L$
  and $E_L-Le\ge c\epsilon^2$ for odd $L$.
* On even rings the ground parity under $(-1)^N$ is
  **exactly $(-1)^{L/2}$**. The gap to the other parity
  is between $c\epsilon^2$ and $C\epsilon^2$.
* In any translation-invariant even-ring ground state
  the occupation law on $k$ prescribed sites differs
  by at most $Ck\epsilon^4$ in total variation from a
  uniform choice of the two alternating words. In
  particular the invariant ground limit has a staggered
  Bragg mass $1/4+O(\epsilon^4)$ for $n_j$. There is also
  string order, uniformly over even intervals of length
  $2m$ up to the entire ring:
  $$
          \left\langle(-1)^{\sum_{i=j}^{j+2m-1} n_i}\right\rangle
                         =(-1)^m+O(\epsilon^4).                  \tag{56}
  $$
* The low physical levels are replicated at momentum
  difference $\pi$ up to $C\epsilon^2 e^{-aL}$, with
  multiplicity as in the [momentum criterion](../marker_exponential_20261219/README.md#statement)
  for energies through $c\epsilon^2$ above the minimum.

A [further spectral-flow argument](PACKED_GAP.md)
bounds the gap above the doublet within the same parity. The statement does
not extend to a detuning approaching zero on the scale
of the [shifted crossover](SHIFT.md).

## A bounded-depth version of the reduction

We use the [pattern criterion](../small_marker_order_20261219/ORDER.md#the-hypotheses-and-conclusion)
with occupation as indicator. The large diagonal price
is the physical penalty $D_{\rm phys}=\sum n_i n_{i+1}$.
Use the [rotations through degree seven](PACKED_CANCEL.md)
before any site-dependent gauge. They preserve parity.
To have strictly bounded support in the rotated Hamiltonian,
implement each exponential of a local sum by fixed-depth
products agreeing through degree seven. Indeed group
disjoint terms by a proper colouring and use the symmetric
forward and reverse product of half steps. Its formal
logarithm is odd and agrees at order one. Given a symmetric
product of order $2r$, compose steps of lengths $a,b,a$
in units of the desired step, with $2a+b=1$,
$2a^{2r+1}+b^{2r+1}=0$. This cancels the first error in
the logarithm and preserves symmetry. Iterate to order
eight. All colours and ranges are bounded, with greedy
extension across a cut. Taylor tails in the scaled
Hamiltonian then cost $O(\epsilon^6)$ locally by finite
depth. Coefficients through degree seven before scaling
remain the original local commutator sums. All degrees
above zero through this order preserve the penalty
individually after grouping by its local change.

Scale by $2/\epsilon^2$ and subtract the packed bulk
value through fourth physical order as in (44). We
claim the pattern inequalities with
$$
        p_i=\epsilon^{-2}[11]_{i,i+1}+[00]_{i,i+1},
                 \qquad \text{error } C|\epsilon|^6 .           \tag{57}
$$
The constants of the local inequalities are independent
of $\epsilon$. A bounded local entry conserving the
penalty and meeting a failed $11$ test at one end
can be charged to nearby $11$ on both ends. Count all
bonds touching the support and any extra test collar.
The physical penalty pays such terms with room to spare.

## Returning the positive windows to the qubits

In the blockade the leading scaled interaction after
the scalar shift is $G-z h$, with
$-z=(\mu-4u+14/3)/2>0$. On cyclic words the tokens
$10$ and $0$ have a unique parsing, the first starting
at each occupied site. The unused zeros are exactly the
right ends of $00$ bonds, so $h=\sum[00]$. Formula (33)
holds without end terms on cyclic words with $M=L-N$,
as follows by expanding the same two pattern counts.
The kinetic entries are interpreted in the **physical**
gauge as follows.

For each possible physical start after a zero, embed
the [positive eight-token matrix](HOLES.md#a-positive-decomposition-on-eight-consecutive-sites)
including the extra bond average with coefficient
$u-139/200$. In its $q$-hole block replace every
eight-token word by the corresponding $16-q$ physical
letters. Undo the sign and phase gauge inside that window,
multiplying basis vectors by $(-i)$ raised to the sum
of their occupied physical positions relative to its
start. This diagonal unitary preserves positivity.
It gives the physical imaginary nearest hop and the
negative distance-two hop; the latter crosses a pair
of hole tokens. No gauge consistency around the ring
is needed. The phase of an entry depends only on net
displacement because the block preserves number.

Sum the embedded operators over starts and counts.
In a legal neighbourhood each bond or triple in token
coordinates is counted with total weight one, and
the $X$ terms cancel by shifting the window by one
token. For a changed entry this counting remains true:
the total length is preserved, the preceding zero
and last zero make the replacement legal, and exterior
tokens are unchanged. These local positive operators
vanish unless there is a $00$ on both ends, since the
zero-hole block is zero. Thus their absolute entries
are bounded locally by (57). Add $-z[00]$ per bond,
giving a strict payment even for isolated defects.
On illegal neighbourhoods all differences with the
retained interaction are paid by $11$ as above.
For diagonal sums this last assertion can be implemented
by a telescoping local correction. The difference has
zero sum on every legal cycle. In the graph of overlapping
legal windows all vertices communicate by sufficiently
many zeros. Thus integrate the residual along paths
to obtain a vertex potential, and extend it arbitrarily
to illegal windows. Subtract its difference everywhere.
The remaining residual vanishes in legal neighbourhoods.
## Remaining payments

The coefficients of scaled degrees one and two
annihilate perfect alternating columns after the
subtraction by [the packed calculation](PACKED_CANCEL.md).
A changed entry is grouped at its changed sites before
testing for defects, so both ends have a nearby failure.
Diagonal residuals can be adjusted by a multiple of
$n_i-n_{i+1}$ to vanish on both perfect windows. Thus
only an $O(|\epsilon|)$ fraction of prices is needed.
At degrees three through five every remaining entry
has at least one failed end after the same grouping:
odd degrees change number, and the degree-four diagonal
on perfect words sums to zero. Pay a small fixed fraction
of the failed price and at most $C\epsilon^6$ on the
other end by Cauchy-Schwarz. These estimates are
entrywise absolute after the positive pieces have been
separated. All incidence counts are bounded. Distribute
price fractions locally to obtain (57). The required
perfect extension property is just alternation between
failures.

The pattern theorem now gives both surface energy
estimates and a random common phase with $O(\epsilon^6)$
per-site error in the rotated basis on even rings.
The [exponential criterion](../marker_exponential_20261219/README.md#statement)
also applies. Its local matrix estimate follows from
the absolute bounds and the pattern theorem's local
subtraction (4) on unions of intervals. Each disjoint
bad base interval requires a failure, giving the
simultaneous cost by (4) after choosing the base length
and then the coupling. The gate norm differences sum
to $O(|\epsilon|L)$ as required for
[physical momenta](../marker_exponential_20261219/MOMENTA.md#a-change-of-frame-that-need-not-commute-with-translation).
## A second indicator inferred from the same words

For a word on an arc define signs up to an overall flip by
$$
                s_{j+1}=(-1)^{n_j}s_j .
$$
On a full ring impose the holonomy $s_{j+L}=(-1)^N s_j$.
An alternating occupation gives a translate of the primitive
period-four word $++--$. Its negative is also a translate.
For each arc take the smallest fractional Hamming distance
of the inferred signs to these four phases. This is a
diagonal function of the original word, independent of
the initial sign. Equivalently compare signs on the
arc of the universal cover, so cuts of the ring do not
change the test.

We apply [the overlapping-interval argument](../small_marker_order_20261219/ORDER.md#2-uniform-energy-for-a-wrong-macroscopic-phase)
to this distance. The following checks explain why no
dual Hilbert space or extra charge assumption is needed.

1. The surface and local subtraction estimates (3),(4)
   already hold for the original rotated Hamiltonian.
   On a zero-price arc the inferred signs follow a perfect
   four-phase pattern. Distinct sign phases have a fixed
   Hamming separation on long overlaps.
2. A local move changes an even number of occupations.
   After choosing the common sign on the exterior of
   its support, only a bounded interval of inferred signs
   changes, including for a move through a ring seam.
   Thus the arc distance changes by at most $C/R$ on
   a length-$R$ arc and only moves meeting its enlarged
   arc matter. The absolute entry estimate (57) proves
   exactly the partition bound (5) there, with changed
   constants. The partitions preserve physical parity.
3. The half-interval induction now gives a constant
   lower cost above $eL$ in scaled units for support
   on a bad sign arc at each dyadic size. Indeed the
   initial arc needs a price, three good overlapping
   children would have to agree in a common lift, and
   the same normalized ramps have summable localization
   losses. On the top cover consistency would require
   the sign pattern translated through $L$ to equal
   $(-1)^N$ times itself. For even $L$ this forces
   $(-1)^N=(-1)^{L/2}$. On the wrong parity subspace
   the final good branch of the top partition therefore
   vanishes. The lower energy bound there is
   $eL+c\epsilon^2$ in physical units.

This proves the parity lower bound by the compatible
surface estimate. For the upper bound use the local
flip of an occupation when both neighbours are empty
in the circuit basis. It commutes with the entire
physical penalty, anticommutes with parity, and has
squared norm on a ground vector at least a fixed
constant at some site by the alternating order. Its
commutator with the remaining Hamiltonian in physical
units has norm $O(\epsilon^2)$ by locality. The Rayleigh
quotient gives the upper bound.

For ground states on even rings the sign holonomy now
matches. The ground-state partition bound (6) and
[nested centred intervals](../small_marker_order_20261219/ORDER.md#3-compatible-surfaces-and-simultaneous-phase-inference)
give a common lifted sign phase up to a global flip,
with $O(\epsilon^6)$ failure at each prescribed site.
Specifically one can continue the signs once around
the ring with their actual holonomy, infer a phase
from the top cover and extend it with the same holonomy.
The centred interval errors sum over dyadic sizes as
in (6). At the two ends of a length-$2m$ arc the
product of the predicted signs is $(-1)^m$ independently
of phase. The actual product is the measured parity
of that interval.

## Returning to physical measurements

The projection onto failure of (56) commutes with every
circuit gate wholly inside or outside the interval.
This follows from parity preservation of every gate.
Conjugating it therefore only involves fixed-size
neighbourhoods of its two ends. The same conclusion
holds around the sampled sites of a fixed local
occupation event. All first-stage gates with angles of
order $\epsilon$ annihilate alternating inputs in their
generators, since each creates or removes an adjacent
pair. In the rotated ground state the norm of such a
generator on its input vector is $O(|\epsilon|^3)$
by the local occupation bound. All later gates differ
from identity by $O(\epsilon^2)$. Thus the finite
product in either local causal neighbourhood changes
the rotated vector by $O(\epsilon^2)$ by telescoping
on that vector. A projected failure amplitude of order
$|\epsilon|^3$ becomes at most $O(\epsilon^2)$, proving
(56) after squaring. This applies to purifications too.

For the common physical occupation phase, compare one
reference site and one other site to the two allowed
alternating pairs. The same argument bounds each failure
probability by $O(\epsilon^4)$. The reference bit is
uniform up to that error by translation invariance and
the adjacent pair bound. A union bound gives the stated
joint law. Modulated Cesàro averaging of its two-point
consequence gives the Bragg mass. All constants are
uniform in separations. This proof uses the
[integer certificate](HOLES.md#reproduction). Codex
GPT-6, 2026-12-19. No independent review.
