# Physical free energy, levels and marker order

**[Proved.]** Use the [finite couplings and hypotheses](LOCAL.md)
of (12), $s=\epsilon^6$, $B=n+6$. Let $f(\theta)$ be the
unrestricted thermodynamic free energy **per $B$ physical
sites** at temperature $\theta$ and $f_T(u)$ that per tape
of the interacting Hamiltonian [(6)](QUANTUM.md). At zero
temperature use ground energy densities. For
$0\le\theta\le c_0\epsilon^2$,
$$
 f(\theta)=a+s f_T(\theta/s)+
       O\!\left(\epsilon^8+\theta e^{-c\epsilon^2/\theta}\right).
                                                                    \tag{13}
$$
The thermodynamic limit is taken at each finite choice of
the couplings. In particular:
* At $\theta=s u$ with fixed $u>0$, the scaled energy
  difference $(f(su)-f(0))/s$ tends to $f_T(u)-f_T(0)$,
  and the entropy per cell tends to $-f_T'(u)$ wherever
  that derivative exists.
* In the entire range $\epsilon^6\ll\theta\ll\epsilon^2$
  the entropy per cell tends to $n\log 2$. All $n$ bits
  are counted, including the last bit when the stationary
  read is absent.
* At zero temperature a compatible translation-invariant
  ring ground state has the physical four-run order below.
  On such rings the mean fraction of uncovered sites in
  the final circuit basis is $O(\epsilon^6)$ for **every**
  ground state.

No assumption on a continuum limit is used. In particular
an entropy plateau with $n$ free bits does not give a
Virasoro charge.

## Unrestricted trace comparison

Use [the good-cell record](LOCAL.md). If $m_0>0$ there are
at most $\binom{L}{m_0} C^{m_0}$ choices of record and
decorations outside good cells. Once uncovered sites are
specified each covered run starts at a cell boundary. The
good payloads are unsampled. The case $m_0=0$ has exactly
$B$ origins. On compatible rings $m_0/B$ is an integer.
Join the good runs in order and complete to $J$ tapes
by inserting $m_0/B$ free tapes. The change from the cut
operator with these extra free factors to $T_J$ has norm
at most $C m_0$ for a defective record. Only finitely
many bounded terms per break and inserted cell are needed.
Thus the price in (12) absorbs this $O(s m_0)$ error and
still leaves a positive fraction. This proves the stated
ground defect bound by comparison with a perfect-block
trial minimum.

Write $Z_J$ for the spin trace at temperature $\theta/s$.
For $\theta>0$, min-max on (12) gives
$$
\begin{aligned}
 B Z_J e^{-(Ja+C\epsilon^8 L)/\theta}
 &\le Z_{\rm phys}\\
 &\le Z_J e^{-(Ja-C\epsilon^8 L)/\theta}
       \left[B+(1+C e^{-c\epsilon^2/\theta})^L-1\right].
\end{aligned}
$$
For the lower bound use compression to the perfect sum.
For the upper bound adding free factors only increases
each defective trace. Taking logs gives (13) since both
finite-range thermodynamic limits exist by bounded end
costs. The same min-max comparison works at zero. The
entropy statements follow by concavity and secants at
$(1\pm b)\theta$, taking $b\downarrow0$ after the weak
limit. For the plateau use $f_T(u)=-un\log 2+O(1)$ at
large $u$, immediate from the norm per tape.

## Levels in a simultaneous limit

For $J\epsilon^4$ sufficiently small the **whole** first
$B2^{nJ}$ list, after subtraction of $Ja$ and division
by $s$, agrees in ordered eigenvalues with $B$ copies
of $T_J$ up to $C J\epsilon^2$. The next level lies
at least $c\epsilon^2$ in physical units above this
packet. Indeed all defective records in the lower
comparison are separated by that order after accounting
for the full width $O(sJ)$ and both norm errors. The
upper bound on each packet eigenvalue follows again
by compression. For $J\epsilon\to0$ even the ordered
levels centred at the bulk densities and multiplied
by $J/s$ physically or $J$ on tapes agree to $o(1)$
by (13). This comparison gives no fixed-coupling gap
in the bit spectrum.
## Physical order at fixed small coupling

On all sufficiently long compatible rings the physical
carrier indicators on any $k$ prescribed sites in a
translation-invariant ground state have law within
$C k\epsilon^2$ in total variation of a uniform translate
of the pattern $1111\,0^{n+2}$. In a compatible invariant
ground limit the spectral measure of the two-site run
start $(1-C_{i-1}) C_i$ has mass
$B^{-2}+O(\epsilon^2)$ at each $2\pi j/B$, including the
uncentred zero frequency. The ground energy on compatible
rings differs from $Lf(0)/B$ by $O(\epsilon^6)$, whereas
incompatible rings cost at least $c\epsilon^2$ above it.

Here are details distinguishing this from an estimate
of the mean defect density alone. Apply the
[pattern theorem](../small_marker_order_20261219/ORDER.md#the-hypotheses-and-conclusion)
in units of $\epsilon^2$ after subtracting the second
and fourth scalar densities, with local error
$O(\epsilon^4)$ in those units. The prices and local
absolute bounds are those of the [spacing
proof](../d4_long_marker_20261219/FINITE.md#from-local-inequalities-to-physical-order)
with the [refined payments](LOCAL.md#full-space-estimates).
The extra circuit colourings have the same bounded
extension property. All degree-six terms can now be left
as bounded local errors. The local coefficient arguments
on perfect windows work also on incompatible rings by
completing each window separately.

For the absolute bound at degree four one must first
remove a possible cancelling diagonal sum. On the finite
graph of overlapping perfect windows with legal colours,
put the residual local diagonal as edge weight, with
windows longer than all tests. Every closed walk has
weight zero, since its sufficiently long periodic repeat
has zero residual by (12)'s coefficient proof. This graph
is strongly connected on extendible windows. One can
place any two far apart with the required phase offset,
fill free bits, and greedily colour the intervening gap.
Thus the weights are potential differences, by integrating
from a fixed vertex. Extend the bounded potential by
zero on invalid windows and subtract its telescoping
difference everywhere. The diagonal residual now needs
a nearby failure pointwise. As in the earlier spacing
proof, group the nonnegative gap allocation before taking
absolute entries. The remainder payments hold entrywise,
and distributing bounded fractions of the prices locally
gives the two inequalities needed by the theorem.

This proves the ring energy statements and a common
pattern in the circuit basis with per-site failure
probability $O(\epsilon^4)$. To return to physical
measurements, anchor the phase at one fixed block of
$B$ consecutive sites. The event that this block and
one other site fit no common phase has projection $P$
of probability $O(\epsilon^4)$ in that basis. For the
full inverse change of basis the conjugated event
projection differs by $O(\epsilon)$ in norm by telescoping
the bounded number of gates meeting these sites.
Taking the triangle inequality on the projected vector
(or a purification) **before squaring** gives physical
failure probability $O(\epsilon^2)$. A union bound
covers $k$ sites. To see uniformity of the phase, assign
an arbitrary phase to an invalid anchor. Two consecutive
anchors fail to assign consistent phases with probability
$O(\epsilon^2)$ by the same bound. Translation invariance
therefore makes the anchor distribution uniform to this
accuracy for fixed $B$. Modulated Cesàro averages of the
two-start correlations give the stated masses.

This argument uses the pattern theorem and (12).
There is no additional numerical extrapolation.
Codex GPT-6, 2026-12-19. No independent review.
