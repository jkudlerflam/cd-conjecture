# Claim ledger

All claims concern the physical seven-state basis, original unbiased
clock, two physical data fields, two complex swaps and original
parity-carrying port, on a chain with compatible nine-site cells.
Energies of the leading one-particle symbol are normalized by
τ=λ²g²w₀². The audit derives the full-Fock quadratic form and the
physical controls at this order. [Physical derivation](audit/README.md)

| Claim | Status and scope | Check |
|---|---|---|
| Five pairs at eight bits, shared between ordered bands 5 and 6 | Proved for the leading symbol. All ten roots are simple and all 55 unordered pair products are distinct. | [Rational audit](audit/pole_rational.json), [grid audit](audit/pole_grid.json) |
| Five pairs at carrier gap greater than .3038487 | Proved for the long and short ordinary-gap inputs. All ten crossings are in band 4. | [Short rational audit](audit/short_rational.json), [short grid audit](audit/short_grid.json), [long audit](audit/ordinary_rational.json) |
| Five pairs at two further physical inputs | Proved for raised gap 1.7409692e−8 (two bands) and gap .1548556081 (band 6). All ten crossings are simple and the 55 pair products distinct. | [Raised gap](audit/raised_rational.json), [faster ordinary](audit/faster_short_rational.json) |
| No six pairs at two real backgrounds for arbitrary imaginary LL and RR | Proved by compactified Bernstein covers at the near-pole and long ordinary inputs. The auditor checked the bound and the Fourier ratio independently. | [Inequality and certificates](algebra/README.md) |
| No six pairs on the imaginary plane of the faster ordinary member | Proved at its exact mass and four real controls, with 71 Bernstein boxes examined over three compact charts. | [Full cover](branches/faster_exclusion.json) |
| Positive-width exclusion around the long ordinary member | Proved by interval Fourier interpolation. Vary mass, L1, R1, Re LL and Re RR independently by up to 1e−15, with both imaginary components arbitrary. | [Arb tube certificate](algebra/ordinary_tube.json) |
| Near-pole obstruction for bounded controls | At seven bits all six real weak controls are covered. At eight bits both real swaps tend to zero, with bounded fields and imaginary swaps. For each such compact set, sufficiently small positive gaps exclude six pairs. No numerical gap threshold in this statement. | [Proof and scope](flows/README.md), [independent full-grid Laurent expansion](audit/pole_limit.json) |
| Closing both skew endpoint gaps at 31 masses | Proved for zero fields and purely imaginary swaps. All 186 projective solutions yield two double determinant zeros and no other unit roots. | [Endpoint derivation](endpoint/README.md), [certificates](endpoint/certified_masses.json) |
| Real four-pair continuation through 51 masses | Bounded search, eleven refined candidates. Two five-pair backgrounds; nine fifth-harmonic zeros have exactly four pairs. Their quartic constant dominates the sum of all nonconstant terms by at least 4.34e9 in the refits. | [Per-candidate results](branches/trace_checks.json), [derivation](branches/README.md) |
| Physical length selection on compatible rings | The existing finite nonzero-port selector applies at ν=12/7, using g=λ=10⁻¹¹ for the first and 10⁻⁶ for the ordinary members. | [Margins and full coefficient spreads](audit/README.md) |
| Twelve crossings elsewhere in the original physical controls, arbitrary-bit growth, exact interacting CFT | Open. The certificates resolve finite leading symbols; actual velocities carry 9τ in microscopic coordinates. | [Exact source interface](INTERFACE.md) |
