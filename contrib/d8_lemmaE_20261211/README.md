# Lemma E for the d = 8 family — WIP, December 11

**Status: work in progress. Nothing here is a result until tagged.**

Goal: prove "Lemma E" of [d8_rg_matching_20261211](../d8_rg_matching_20261211/README.md)
(reduction/README.md §6): integrate out the gapped defect sector of the d = 8 wall
chain while the code sector is gapless and interacting, uniformly in volume J and
inverse temperature β; or a usable weaker version; and state which rigorous notion
of "c grows" follows.

Workstreams (parallel Claude Opus 5.5 subagents, one folder each):

- `truncation/` — optimal-truncation (exponentially small remainder) version of
  Lemma A and Theorem F: windows exp(−c t^-5) ≲ T, J ≲ exp(c t^-5).
- `construction/` — attempt at Lemma E itself: defect excursions as local even
  insertions on the code (operator-level Dyson/Feshbach expansion), abstract
  hypotheses, toy model with static defects, exact location of what fails.
- `c_notion/` — which rigorous notion of "c grows" follows (Fermi-point count,
  T² coefficient, Casimir coefficient, correlation exponents).
- `toy_numerics/` — finite-size tests: gapless free code + gapped neutral defects,
  is the induced correction local (non-extensive in gaps)?
- `adversary/` — attacks every claim before it is tagged.
