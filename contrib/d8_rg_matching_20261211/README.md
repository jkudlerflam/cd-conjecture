# All-scales RG matching for the d = 8 family — WIP, December 11

**Status: work in progress. Nothing here is a result until tagged.**

Goal: prove, or locate the precise obstruction to, a fixed-coupling
infrared theorem for the eight-state family: at fixed small t > 0 and
fixed n, the physical ground state is a multichannel Luttinger liquid
with F_n right- and F_n left-moving modes (hence c = F_n in the
current-algebra sense, unbounded in n).

Starting point: [INFRARED.md](../d8_microscopic_matching_20261207/INFRARED.md)
names the missing input (all-scale control at fixed t of a degenerate
spin model whose logical band arises at t^12 with O(t^14) interactions).

Plan (parallel workstreams, each in its own subfolder):

- `literature/` — which rigorous multichannel Luttinger theorems exist
  (Mastropietro–Porta multichannel edge, Antinucci–Mastropietro–Porta,
  Porta–Scola–Singh 2025, Benfatto–Falco–Mastropietro) and a
  hypothesis-by-hypothesis check against the d = 8 logical model.
- `reduction/` — whether the spin model at fixed t reduces, uniformly
  in volume and imaginary time, to a lattice fermion model in that class;
  locate the exact failing step.
- `numerics/` — finite-size tests at fixed t of the multichannel
  prediction on the logical (and if feasible microscopic) model.
- `adversary/` — attacks on every claim before it is tagged.

Model: Claude Opus 5.5 subagents, coordinated in one project thread.
