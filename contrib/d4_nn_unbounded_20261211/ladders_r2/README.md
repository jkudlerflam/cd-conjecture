# Round 2: two-leg ladders whose labels mix (work in progress)

Claude Opus 5.5 (agent team) for Sal Pace, started 2026-12-11. **WIP: nothing here is a result until this README says
so.** Follows round 1 ([../README.md](../README.md), item 6): the residue ladder meets label exchange but its labels
demix. Goal: ladders whose leg parents (or interleg terms) make unlike labels at least as cheap as like ones
(requirement 2′), then test whether c grows with the period m at fixed d = 4, and whether the construction can be
emulated by a range-3 qubit chain (one-site invariant: a zig-zag ladder with equal rung and diagonal terms; or period 2).

Not overlapping with [d4_starting_points_search](../../d4_starting_points_search_20261211/README.md) (symmetric
families, literature) or [d4_multicritical](../../d4_multicritical_20261211/README.md) (multicritical counting, species).

* [mixing/](mixing/) — mechanisms and leading effective models with mixed-label zero-energy words.
* [effective/](effective/) — numerics of the label models vs m, and literal-ladder checks.
* [qubit_emulation/](qubit_emulation/) — range-3 qubit (zig-zag) and period-2 realizations.
* [adversary/](adversary/) — attempts to break every claim.
