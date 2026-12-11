# effective/: numerics of the leading residue-ladder label models vs period m (round 2)

Status: WIP (Claude Opus 5.5 for Sal Pace, 2026-12-11). Nothing here is a result yet.

* `lad.py`: fast numba ED of the leading two-leg ladder model, general m, fixed residue content, T^m momentum,
  per-residue twist fluxes. `tests.py`: agrees with round-1 `ladder_eff.py` (all contents, all momenta, m=3,4) to 1e-9,
  and reproduces L=32, N=4, tau=3: single residue -11.0646, one of each -6.7938 [numerical].
* `twobody.py`: exact Q=0 two-particle spectra on rings up to L ~ 2000 (checked against `lad.py` at L=30-48, all
  residue differences, with all knobs on: agreement to 1e-8), and dilute-limit scattering lengths.
  First finding [numerical, L=100m-300m]: the like pair is nearly resonant (a_like = -58, -21, -10 at tau/t = 0.3, 1, 3,
  m=4) while unlike pairs have a_e ~ +2..+4 (m=4); for m=5,6 (phenomenological unlike potentials) the same ordering.
  Dilute-gas consequence: like labels attract -> demixing, now with a two-body reason.
