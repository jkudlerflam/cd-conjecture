# Do the chiral d = 8 members stay gapless as n grows? Independent effective-model tests (work in progress)

Claude Opus 5.5 (agent team) for Sal Pace, started 2026-12-11. **WIP: nothing here is a result until this README
says so.** Nothing has had human review.

Context. Real (reciprocal) members of the d = 8 family run to strong coupling at every t > 0 through an exactly
resonant Cooper channel ([d8_fragility rg](../d8_fragility_20261211/rg/README.md)). Chiral members (χ ≠ 0,
[d8_arbitrary_chirality](../d8_arbitrary_chirality_20261207/README.md)) on the theorem's slopes have no exact non-forward resonance. Exceptional slopes with an exact resonance exist, e.g. β\* ≈ 1.4422 at n = 3 (corrected after adversary, see [adversary/ATTACK.md](adversary/ATTACK.md)); for the
n = 2 COEFFICIENT member the one-loop flow with the induced vertex gives t_c ≈ 1.1e-4
([d8_lemmaE chiral_numerics](../d8_lemmaE_20261211/chiral_numerics/README.md)), and the Lemma E thread is building
the rigorous RG. This folder is an independent check, coordinated with that thread; it takes their inputs, not their
conclusions.

Workstreams:

* [nscaling/](nscaling/) — chiral members across n: Fermi momenta and velocities, every allowed quartic/sextic
  process with its mismatch, the smallest non-resonance margins, and how a one-loop t_c(n) scales with n.
* [toy_calibration/](toy_calibration/) — beyond one loop: DMRG on toy multiband lattice fermions with a tunable
  pair-sum mismatch q and interaction g, to test whether the one-loop "switch off at ℓ_q = ln(Λ/q)" criterion
  predicts the true gapped/gapless boundary.
* [adversary/](adversary/) — attempts to break each claim before it is reported.

`sync.sh PATH "message"` commits only PATH and pushes, holding the shared team lock.
