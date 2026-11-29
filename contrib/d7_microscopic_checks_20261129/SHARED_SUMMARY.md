# Seven-state microscopic results

The coefficient-simple reciprocal n=6 seed has ten simple Fermi points
and permits transfer between **all ten pairs of distinct Cooper
channels**. Its weak real coefficient spread is 18.27. In the
(+k,−k) creation convention every off-diagonal transfer is positive,
from 1.72678e−5 to 1.62600e−4 times g²t₀. The smallest physical
cell-momentum slope has magnitude 1.80877e−16 t₀. Three independent
calculations agree in all 25 matrix entries. The real symmetry
allows the resonant processes at this leading order. [Signed matrix,
microscopic inputs and separate slopes](COOPER_N6.md).

The first four-flavour model produces eight simple one-body crossings
when assembled from its seven physical states. With the same six weak
controls, rescaled by t₀=λ²g²v₀⁴, changing g eventually removes all
eight. At g=10⁻⁴, adding 10⁻¹⁰ to the normalized common density μ
recovers them. The independent 50-digit product spectrum and the
rational calculation with an all-orders-in-g remainder bound agree.

| n | g | Normalized density | Quadratic zeros | Min pair chord, lower bound | Full local interaction / slow slope |
|---:|---:|---|---:|---:|---:|
| 3 | .001 | Published | 6 | .01527 | .0767 |
| 3 | .01 | Published | 4 | .01488 | 3.35 |
| 4 | .000001 | Original | 8 | .01908 | .00237 |
| 4 | .00001 | Original | 8 | .01525 | .240 |
| 4 | .0001 | Original | 0 | — | — |
| 4 | .0001 | μ+10⁻¹⁰ | 8 | .00650 | 23.1644 |

All roots and chords here concern the vacuum-normal-ordered one-body
part of the λ² coefficient. Each norm ratio uses the slowest branch at
that same finite g and cell momentum. The retuned slope is
7.3348242942e−11 t₀. Exact full-Fock norm bounds put its ratio strictly
between 22.985 and 23.344. The n=3 ratio at g=.01 would be 7.64 if
compared with the smaller original g→0 slope. [Physical parameters,
computational results and units](INTERFACE.md) · [Exact norms](FOCK_NORMS.md).

There are also conversions for which all one-body crossings stay simple
but two distinct pairs carry the same total momentum. One such g lies
in (.002577738,.002577740) at n=3 and another in
(.000027353264,.000027353266) at n=4. In each bracket the selected
four-mode interaction matrix element has a strictly positive lower bound.
This locates a concrete exception to nonresonance amid nearby successful
finite samples. Its infrared flow has not been determined.
[Collision and interaction certificates](finite/README.md).

A separate computation reconstructs the five-flavour candidate on six
physical sites per cell, using the complete vacuum and one-particle
sectors. It reproduces its eight crossings and n=5 slowest slope
7.33195e−10 t₀. This adds a physical check at the next cell size, with
the same four Fermi pairs. [Five-flavour comparison](literal/n5_eight_comparison.json).

For a literal finite port, all 256 ordered energies in two open four-flavour
cells agree with the exact-in-g second-order matrix within 6.50e−15 t₀
at the retuned g=10⁻⁴, λ=10⁻¹³. This finite-volume bound requires a
large coefficient hierarchy. The independent audit also verified the
coordinator's nonzero-port selection of the compatible cell pattern
under its stated hypotheses. A volume-uniform effective Hamiltonian and
the interacting microscopic central charge remain open. [Open-pair
bounds](FINITE_PORT.md) · [Sector proof review](auditor/PROOF_REVIEW.md).
