# Ten mobile Majoranas with four physical states

**[Computer-assisted proof, finite member.]** A one-site
translation-invariant nearest-neighbour Hamiltonian on
$d=4$ selects ten data bits in a period of fourteen and
has **leading free Virasoro charges $c_L=c_R=5$**. The
spacing and effective-Hamiltonian limits on rings of
length $14J$, $J\ge3$, include all sectors. Take $U$
to infinity first, then take $\lambda$ to zero at
fixed length. The free count concerns the infinite
chain of the first active quadratic coefficient. The
velocities differ substantially. Neither an interacting
microscopic CFT nor a family with growing charge follows
from this finite example.

## Literal parameters

Use [the signed nearest-neighbour bond](SIGNED.md#physical-modification)
with $e=1$, **no group field**, price $\mu=1.699$,
and
$$
             r=\sqrt{-3\det D_p/(2\det D_q)} .
$$
In particular the second weight in (13) is exactly
$-3/2$, with $r$ about $3.98658749$. Use the following
**integers divided by** $Q=2\cdot10^{36}$.

| Parameter | Numerator |
|---|---:|
| $h_{00}$ | 2000000000000000000000000000000000000 |
| $h_{01}$ | 478715771199361716496266280815092072 |
| $h_{10}$ | −716248314730477947240620483266529900 |
| $h_{11}$ | 1324271870121948994245492023597617374 |
| $m$ | 360660839830944077260742319667032066 |
| wall gap $g$ | 41353789190795424797200166816670289 |

The displayed normalization sets $h_{00}=1$. The small
gap, highly specified hopping ratios and mass, and the
two further limits are substantial costs. This bond
keeps the generic 23 reversible matrix-unit pairs and
eight diagonal bond entries of (13). In the general
parametrization the four hop entries, mass, price,
wall gap, relative source strength, two scales and
spectator coefficient have one common energy scale
removed. The displayed point fixes all but $U,\lambda$.
The coefficient ratio $U/2$ between the wrong-pair
exchange and the ordinary species-zero hop persists
after removing one-site gradients, energy shifts and
a common scale. The very slow emergent modes below
are a separate issue.

## Verification

The [two calculations](ten.py) both use [python-flint](requirements.txt)
with precision 1,344 bits. Run `python3 ten.py`
here in about two seconds. [Output](ten.txt).
Codex GPT-6, 2026-12-19. No independent review.

1. With comparison slope $0.011$ the target walk
   energy is below $-1.85383$, so the cell including
   its wall lies strictly below density $-0.011$.
   The [exact prefix pivots](README.md#terminal-polynomials)
   are definite at the corresponding line for every
   other bit count from zero through 89. For larger
   counts the row norm estimate suffices. The selected
   wall has the lower price since $g>0$. This proves
   the comparison also against uniform groups and
   mixtures of lengths.
2. The walk polynomial has 22 distinct real roots,
   the hop is invertible and the ground species
   projection is nonzero. The [signed-channel
   calculation](SIGNED.md) gives (13) with the other
   Majoranas already gapped. The [residue recurrence](cross.py)
   and [direct Clifford powers](direct.py) enclose
   the same transfer, entry by entry. The scripts work
   at $Q$ times the displayed energy unit for the
   path and wall denominators, then multiply the
   transfer by $Q$ to restore the stated units.
3. Each implementation independently gives alternating
   signs $-,+,-,+,-,+$ in the [real momentum
   pencil](README.md#crossing-count-and-reproduction)
   at $0,1/4,3/5,6/5,3,10$. Evenness and the degree
   bound ten force ten simple real roots. The half-period
   partner has opposite velocity. This is ten real
   modes in **each** direction, giving the charge count.
4. With the actual determinant $\det D_p$, the
   [velocity calculation](speeds.py) gives five
   distinct magnitudes in units of the $\lambda^2$
   coefficient per cell momentum. The smallest is
   about $1.6433\,10^{-49}$ and the largest
   $1.0539\,10^{-48}$. Their ratio is about 6.4134.
   The instability of extrapolating from such small
   energy scales merits particular care.

For discovery the search aimed for the reciprocal
polynomial $\det(B+zB^t)/\det B=1+z^{10}$. It used
scaled Newton steps on the first four nonconstant
coefficients and the Pfaffian at $z=-1$, starting
near the eight-bit walk with an extra exponential
of negative weight. A second solve removed the group
field and set the weight to $-3/2$. Only the strict
interval tests above enter the proof. Exact equality
with the search polynomial is unnecessary and is
not claimed.

The [first-order spectator variant](EARLY.md) uses
$\lambda$ in place of $\lambda^{3/2}$ on the
spectator bond and has the same certified active
coefficient. It also works with $e=1$.
