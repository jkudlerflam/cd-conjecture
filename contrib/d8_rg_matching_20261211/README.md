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

## Synthesis after the first round (December 11, after audit)

**Status: no fixed-coupling unbounded-c theorem at d = 8. The obstruction is
located, with three further independent gaps.** Every item below was attacked
in [adversary/ATTACK.md](adversary/ATTACK.md); verdicts are in brackets.

What now holds:

- The selected-sector physical model equals, for every finite order K, a
  genuine lattice fermion model with n orbitals per cell, one-cell
  translation invariance and exact U(1), up to a quasi-local remainder of
  norm O(t^K) uniform in ring length; defects cost at least λ/2 = t^5/2
  above the decoded code energy. [proved in reduction/, confirmed;
  correction: t_0 depends on K, so at fixed t only K ≲ t^-5 is usable]
- Low eigenvalues and free-energy density transfer in windows
  t^{K+3.5} ≪ T ≪ t^12, J ≪ t^{-(K-8.5)}. [proved, confirmed with the same
  K caveat; selected wall sector only]
- Porta–Scola–Singh 2025 Thm 2.6 covers 1D lattice fermions with any even
  number of Fermi points, unequal velocities, no time-reversal hypothesis,
  one counterterm per Fermi point with μ fixed. So the interacting Fermi
  points are outputs, not extra controls. [read, independently re-read]
- At n = 2 the forward-scattering one-loop β vanishes. [numerical/heuristic]

The precise obstruction ("Lemma E", unproved): a polymer representation,
uniform in β and volume, of defect excursions as local even vertices on the
gapless, interacting code sector. Existing gap-perturbation and
cluster-expansion theorems need a gapped or Gaussian low sector; the
constructive-RG papers integrate out only quadratic fermionic bands; and the
defect sector mixes fermion-like and boson-like letters (no local fermionic
grading, Lemma C), although its excursions are charge neutral. [confirmed as
first structural gap]

Independent gaps that remain even if Lemma E is proved:

1. No theorem outputs a Virasoro c for an interacting non-integrable 1D
   fermion system; a T² free-energy theorem gives Σ_a 1/|v_a|, not F.
2. Entropy of competing wall sectors at T > 0 is uncontrolled.
3. Quantitative scales are extreme. At n = 2 the order-t^14 term contains a
   ≈4.6×10^5 |T00| right-cell parity term; the leading band has speed
   ≈1.8×10^-4 and the smallest pair-sum gap is 1.9×10^-4 rad, set by χ alone.
   Self-consistent Hartree–Fock keeps F = 2 only for t ≲ 2×10^-4 and
   phase-separates above. The t^15 payload-dependent diagonal terms were
   never computed; a coefficient ~10^-6 would swamp the band unless
   t ≲ 4×10^-5. [numerical, confirmed; t^15 term unverifiable]

Next steps: compute the t^15 diagonal terms at n = 2; attempt Lemma E in a
toy model (gapless free code + neutral gapped defects); check the bare
interaction class against Porta–Scola–Singh's kernel assumptions.
