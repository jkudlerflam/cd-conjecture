# Scoring the round-2 ladder candidates (work in progress)

Claude Opus 5.5 (agent team) for Sal Pace, started 2026-12-11. Nothing here has had human review. Supports
[ladders_r2](../../d4_nn_unbounded_20261211/ladders_r2/README.md): does c grow with the period m?

* [labelchain_m/](labelchain_m/) — independent c_label vs m = 3..6 on the uniform label chain (= anisotropic SU(m) line).
* [ladder_fd/](ladder_fd/) — total c of the leading ladder model at finite density at the m = 3, 4 mixing points.
* [adversary/](adversary/) — attempts to break both.

## Result (adversarially checked)

* **m = 3 literal mixing point (Vp = Vm = −2.2t), leading ladder model: total c = 1 at ρ ≥ 1/9 [numerical].** Only two
  of three residues mix, and their label mode is gapped (Δ_s ≈ 0.76t at L = 48, N = 8, not scaling as 1/L; K_s falls
  through 1 to 0.22). Entanglement readings of 1.4–1.9 are a crossover on a ~17-rung label length. Undecided for
  ρ ≤ 1/12. [ladder_fd/NOTES.md](ladder_fd/NOTES.md), [adversary/ATTACK.md](adversary/ATTACK.md).
* m = 4 (λ_like point, range 5, not NN): all four residues present at small N, but label velocity ~10–100× below charge
  velocity [heuristic]; no c estimate possible by ED.
* Uniform label chain c vs m: stopped with partial raw data; not pursued since no NN ladder realizes it.

So the round-2 ladder does not give c growing with m at d = 4 NN: at its only NN mixing point, c = 1.
