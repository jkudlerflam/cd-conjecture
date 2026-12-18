# A rate for a single vacancy contact and its kinetic excess

## Claim

**[proved]** On the labelled cover of a one-vacancy lift, take any
fixed finite-dimensional Hermitian material bond, acting on
consecutive occupied sites in a one-site translation-invariant
nearest-neighbor ring. Hopping into a vacancy has amplitude $-t<0$,
the occupied block is $J h$, and the occupied-number chemical
potential is zero. Set $s=J/t\downarrow0$ and $L\ge s^{-1}$.
Choose a definite occupied-number ground state of the cover that
minimizes over **all** particle counts and internal states. The
physical alphabet has one more letter than the material alphabet.

Let $A_j$ indicate adjacency of material labels $j,j+1$.
For **every fixed** $m$, uniformly in $j$ and all internal
contractions $B$,
$$
 |\langle (A_j-\alpha_*) B\rangle|
              \le C_m[\log(1/s)]^{-m},\qquad
                 \alpha_*=\tfrac12-2/\pi^2 .
$$
The same rate holds for all the fixed-degree physical cut tests
of [RATES](RATES.md). In particular one can sum the contact errors
over any fixed power of $\log(1/s)$ and still get $o(1)$.
This is quantitative in the asymptotic order. The constants are
not evaluated.

**[proved]** For the positive particle and hole kinetic energy
squares $X_j$ in [ENERGY](../vacancy_excess_20261218/ENERGY.md),
$\sup_j X_j=o(s)$ in hopping units. The rank is measured on the
output of the field. The preceding estimate on growing windows
is thus strengthened to a single rank. See [SHARP](SHARP.md).

## Status and scope

The argument uses the ability to insert and remove particles
from an unrestricted global minimizer in the estimates of
[PACKETS](../vacancy_excess_20261218/PACKETS.md). The earlier
[tagged result](../tagged_vacancy_20261218/) with no rate still
has wider scope for prescribed densities and material restrictions.
No rate at a prescribed particle count, no kinetic statement for
the cyclic quotient alone, no finite-coupling CFT or central
charge, and no uniform total energy of a translated domain are
deduced. This is progress on
[issue 1](https://github.com/jkudlerflam/cd-conjecture/issues/1).
The earlier [block energy comparison](../tagged_vacancy_20261218/COMPARISON.md)
uses two different ground states. One must check the hypotheses
on each of them before applying a rate there.

## Argument

The proof uses the exact rank shift of a transfer across a cut.
Average many such transfers on geometrically increasing length
scales. After centering, the transfer is small on every subspace
with a bounded number of excitations relative to a finite set of
Fermi orbitals. Repeated commutators give bounds for high finite
differences in the rank. The CAR then express local cut observables
as a finite expansion in those differences, normalized by the
identity that each particle occurs at one cut. Taking the observable
$n_0 n_1$ in [RATES (1)](RATES.md) gives the contact formula above
since $2\omega(n_0 n_1)=\alpha_*$.

A separate recentering of the wave packets gives the sharp kinetic
bound. A rank selected by its particle can occur at most once in
the recentering sum. For a cut in an empty gap the extra multiplicity
is controlled by the gap tail.

## How it was established and checked

- Author and AI assistance — Codex (GPT-6), 2026-12-18.
- Same-model checks of the finite-difference sign, Gram bounds,
  ordered cut and recentering. No human or independent review claimed.

## Reproducing

Run `python3 contrib/vacancy_rate_20261218/check.py` with NumPy
(about two seconds). The test checks ten nested commutators, a
four-pair projection matrix and 45,837 recentered count windows.
The largest commutator error was below $2\,10^{-15}$ and the
smallest transfer magnitude was above 0.054. These finite checks
do not establish an asymptotic rate.
