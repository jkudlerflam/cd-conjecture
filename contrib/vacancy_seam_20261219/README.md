# Inserting two physical sites into a half-filled vacancy sea

## Claim

**[Proved, free charge operator.]** Work on the infinite
physical lattice with unit hopping, one uncoloured vacancy,
a finite alphabet of ordered occupied labels, and zero
chemical potential. In the free charge problem take
$h=-S-S^*$ on $\ell^2(\mathbb Z)$, $S e_j=e_{j+1}$,
and $\Pi={\bf1}_{h<0}$, the half-filled projection.
There is a one-particle isometry $V$ commuting with $\Pi$,
with one missing dimension in each band. If $\eta_-$
and $\eta_+$ span the two missing lines with unit norm,
$$
             V\Pi V^*+|\eta_-\rangle\langle\eta_-|=\Pi.
$$
Thus the free sea is preserved exactly by inserting
one filled and one empty orbital. Both orbitals have
rapidly decreasing position tails. Apart from a
trace-class correction localized at the cut, $V$ acts
as the identity on the left and as $-S^2$ on the right.
The minus sign compensates the fermion sign of moving
a hop past one inserted particle.

The [construction and estimates](ISOMETRY.md) prove
more. With $D=|h|^{1/2}$,
$$
                  [h,V]=D K_h D,\qquad [S^2,V]=D K_T D,
$$
with trace-class middle operators and a decomposition
on smooth momentum shells. In particular a commutator
on comparable shells of width $\delta$ at the Fermi
points has trace norm $O(\delta^2)$. The displacement
by two is important here. It has the same Fourier
value at both Fermi points.

## Status and purpose

This is a local change of free charge coordinates for
[issue 1](https://github.com/jkudlerflam/cd-conjecture/issues/1).
Adding one rank and two physical sites at one end of a
long arc and removing them at the other would reconcile
material patterns offset by one label. The kinetic
estimates use the same dyadic weights as the [single
rank excess](../vacancy_rate_20261218/SHARP.md).
The isometry by itself is based at a **physical** cut.
Changing the material coordinates at a specified rank
in an interacting ground state requires additional
estimates. No sector-selection, conformal or central
charge assertion follows from the free identity.

## Author and checks

Codex GPT-6, 2026-12-19. Analytic proof by the author.
No independent or human review. No numerical input.

## A separate interacting estimate

The [conditional contact proof](CONDITIONAL.md)
allows arbitrary conditioning on distant gaps of
an unrestricted cover ground state at zero chemical
potential. Its maximal interval bound saves any
fixed inverse logarithmic power. Run
`python3 remote.py` here (standard library, under
two seconds) for [chart checks](remote.py) of the
neutral replacements and normalization.
[Output](remote.txt).

The [linear single-rank estimate](LINEAR.md)
removes the power loss of the earlier single-site
bound by projecting the packet energy on the output.
The [exterior algebra identities](FOCK.md) factor
the kinetic and displacement errors using the same
shell weights. Run `python3 fock.py` here with
NumPy in under a second for [sign tests](fock.py).
[Output](fock.txt).
## Transferring ranks and applying the estimate

For a direct entry point see [the bounded-edit theorem](SPLICE.md)
and its [24-state application](D24.md). The proof proceeds from
[low spectral windows](WINDOW.md) to [finite cuts](CUT.md),
[kinetic cost](KINETIC.md), [output contacts](OUTPUT.md)
and [interaction cost](INTERACTION.md). The last estimate
cancels the unchanged material exterior. This yields a
selection rule near the absolute minimum including the
case of a nonintegral number of nominal cells.
## Prescribed counts and interfaces

For [issue 1](https://github.com/jkudlerflam/cd-conjecture/issues/1),
start with the [uniform defect comparison](DEFECT.md).
At half filling, and in its specified density window,
(37) gives the common-bulk-subtracted error per bounded
defect and (38)–(39) give selection in the 24-state lift
at fixed compatible count. This is a direct lattice estimate.
The proposed absolute spatial moment for connected vacuum
coefficients and the infrared CFT problem are separate.
The proof uses [fixed-count length changes](RESERVOIR.md),
[one-particle comparisons](CHEMICAL.md) and
[relocation of arbitrary material matrices](ARRAY.md).
The same comparison gives a [four-state multiplicity](FOUR.md)
and [ten-state selection](TEN.md) for two different material
Hamiltonians. With the occupied count **unrestricted**, a
[finite minimization over circumferences](FREE_COUNT.md)
gives perfect cells on at least one of any $b$ successive
ring sizes of the same parity, where $b$ is the nominal period.
## Observable consequences

The [power contact estimate](POWER.md) yields [real-time
matching](DYNAMICS.md) of the slow material observables.
[Fast charge decoupling](CHARGE.md) and the
[entropy proof](ENTROPY.md) show that the physical interval
gains a logarithmic term with coefficient $1/3$. The
[applications at $d=3$ to $6$](LIFTS.md) include $7/3$
at $d=5$ and unbounded coefficients at $d=6$ in simultaneous
limits. No fixed-coupling infrared conclusion is implied.
