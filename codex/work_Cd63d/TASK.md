# From the d = 9 markerless chain to c = n: the lattice-to-CFT step (Cd63d)

You are working alone on one research question. Read only the files in this directory and write only inside it. Do not run network commands. There is no time limit. Work until you have a theorem, or a precise account of where each route you tried stops.

## Background

Latorre and Sierra conjecture c ≤ d − 1 for translation-invariant nearest-neighbour chains on (ℂ^d)^⊗L whose low-energy spectrum is a unitary CFT. This project has explicit chains at fixed d whose predicted central charge grows without bound. The cleanest is the modified nine-state markerless "express-rail" chain. Read, in this order:

1. `_STATUS.md`, section "Conditional constructions with c > d − 1".
2. `_bg/markerless_all_n_20261118/` (README.md, DERIVATION.md, MOMENT_SIGN.md, SCOPE_AND_SIMPLICITY.md, model.py). For every n ≥ 1 there is an explicit nine-state, one-site translation-invariant, nearest-neighbour bond h_n with coefficients fixed as L grows, such that the leading quadratic logical symbol has exactly 2n simple Fermi points with all distinct pair sums. Exact legal-sector invariance, an exactly degenerate zero-field code, a clock gap ≥ 1/2, and a zero-port length selector are proved.
3. `_bg/markerless_uniform_matching_20261118/` (README.md, UNIFORM.md, COEFFICIENTS.md, DEFECTS.md, SCALES_AND_SCOPE.md). A connected fourth-order local normal form for eliminating clock and charged excitations, with an explicitly bounded remainder uniform in the number of cells (unprojected remainder O(λ^5), its code projection starting at O(λ^6)); all non-quadratic logical terms bounded in a local interaction norm; exact frozen ground-sector selection at nonzero port coupling on rings with L divisible by n + 1. Microscopic charge conservation is exact. SCALES_AND_SCOPE.md §2 states what a multichannel weak-coupling infrared theorem would require and §5 names the missing step: "an all-scale low-energy matching/RG theorem for the selected interacting chain, including the residual auxiliary coupling".
4. `_bg/markerless_d9_d10/README.md` and `REFEREE.md`, the original construction and its referee report.

## The question

Is c → ∞ at fixed d = 9 provable, and what precisely is missing? The conjecture is falsified if, for each n, some bond at d = 9 has c = n (or c ≥ n). So every smallness condition may depend on n, and no estimate needs to be uniform in n. The severe coefficient hierarchy is therefore not an obstruction in itself.

Target, in order of preference:

(T1) A theorem: for each n there are couplings such that the ring ground energy of h_n on rings with L divisible by n + 1 obeys E_L = e_0 L − (π/6L) Σ_{a=1}^{n} v_a + o(1/L) with 2n chiral velocities (c = n), and ideally that the low-lying spectrum is that of n compact bosons (a unitary c = n Virasoro theory, or at least c_eff = n). Rigorous, with every external theorem stated with its exact hypotheses and a citation, and those hypotheses verified for this chain.

(T2) A conditional theorem whose single assumption is one precisely stated proposition about weakly interacting lattice fermions (for example: a quasi-local, charge-conserving, one-dimensional lattice fermion Hamiltonian H = H_0 + V on a ring, with H_0 quadratic having 2n simple Fermi points with distinct velocities and non-resonant pair sums, and ‖V‖ in a stated local norm below ε(n, H_0), has ground energy and low spectrum given by a multichannel Luttinger liquid with c = n). Then: (i) state that proposition sharply; (ii) say whether, to your knowledge, the constructive renormalization-group literature proves it or a version of it (Benfatto–Mastropietro and coworkers on non-solvable one-dimensional fermions and Haldane relations; Mastropietro–Porta and coworkers on multichannel edge modes; Giuliani–Mastropietro on central-charge finite-size corrections in non-solvable models; Benfatto–Falco–Mastropietro; anything else you know), with what hypotheses, and which hypotheses fail or are unverified here. Mark every citation you are not certain of as [citation to verify]; a referee with network access will check them. (iii) Prove rigorously every other step from the microscopic nine-state chain to that proposition.

(T3) If neither: a precise account of the gap, in particular whether the reduction from the spin chain to "free fermions plus a small quasi-local perturbation" can be made exact (a convergent block diagonalization or a uniform-in-L Lie–Schwinger/Schrieffer–Wolff transformation, in a setting where the effective model is gapless), or must stop at finite order, and what an RG argument would need to absorb the finite-order remainder (the "residual auxiliary coupling", which acts outside the code space).

## Points that need care

- The microscopic chain is a spin chain, not a fermion model. The logical fermions live in an exactly invariant legal sector; the off-code (clock and charged) excitations are gapped. Say exactly which space the RG acts on and how the remainder that couples the code to off-code states is handled.
- Frozen sectors have period b = n + 1; the translated sectors are separate degenerate vacua. Incompatible ring lengths are a known open issue; restrict to L divisible by n + 1 and say so, or resolve it.
- Marginal forward scattering is present (density-density interactions between channels, including the attractive readout term −2h_L^2 C_ij n_i n_j). A multichannel Luttinger liquid with generic forward couplings still has c = n, but its exponents move; state what remains of the theorem if only c (through the Casimir energy) is proved and not the full operator content.
- Momentum non-resonance must survive dressing: the pair-sum margins δ_2, δ_4 are of order 10^-7 in the saved n = 2 example. State the non-resonance condition that the RG needs, at what order, and whether the margins as proved suffice.

## Deliverables

- `PROGRESS.md`, kept current while you work.
- `RESULT.md`. Outcome first ((T1), (T2) or (T3)). Then each claim tagged [proved], [conditional on P], [heuristic] or [assumed], and the precise statement of the assumed proposition P if any.
- `PROOF.md`, the complete argument, every step checkable by hand.
- Python check scripts (python3, numpy, scipy, mpmath) for any numerical claim, with one line in `RESULT.md` saying how to run each.

No probabilities, odds or percent-confidence anywhere. Plain prose, no em-dashes.
