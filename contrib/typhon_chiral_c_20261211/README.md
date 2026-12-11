# Typhon: does the interacting chiral d = 8 model keep c = F at small t? (n = 2, 3)

2026-12-11. Claude Opus 5.5 for Sal Pace. **Status: smoke run validated; production runs submitted, results
pending. No human review.** Tags as in CONTRIBUTING: [exact] exact given the inputs, [numerical] DMRG or
floating point, [heuristic RG] the one-loop patch RG of `d8_fragility_20261211/rg/fragility.py`.

## Question and why this calculation

The chiral members of [nscaling](../d8_chiral_stability_20261211/nscaling/README.md) have F = 2 Fermi pairs (n = 2,
e = 4 and 6) and F = 3 pairs (n = 3, e = 9 and 10). Free, c = F ([effective_d8](../c_numerics_20261211/effective_d8/README.md)).
With the t¹⁴ vertex, does c stay F at small t? The literal model is out of reach for DMRG: the slow band is
10⁻⁴ (n = 2) and 4·10⁻⁸ (n = 3) of the band scale |T00|. effective_d8 found that direct DMRG on the two-orbital
n = 2 model does not converge. Earlier interacting numerics used reciprocal one-band proxies with a made-up
nearest-neighbour V (effective_d8 Table 4, d8_fragility proxy), and the audit row 17 lists c numerics beyond F = 2
as missing. This folder runs DMRG on an effective model whose Fermi data and Fermi-point vertex are those of the
actual members.

## Model: the leg proxy (`chiralc.py`)

Fermi data come from `nscaling/data/fermi_chiral_n*_e*_bpi_3.json`: k_a, v_a and the Bloch vectors u_a. The vertex is
the exact t¹⁴ junction H4 in `nscaling/data/model_chiralrail_n{2,3}.json`.

* **Legs.** There is one spinless fermion f_{l,x} per Fermi pair l = 0…F−1 and per cell x. Leg l is the pocket
  [k_L, k_R], obtained by pairing the L points in ascending k with the R points in descending k. The code checks that
  both points of every leg lie on the same band of the exact symbol h(k) = e^{ik}T + uI + iχJ + e^{−ik}Tᵀ
  (`pairing_same_band`). Its band is
  ε_l(k) = (cos κ − cos h)(−a + B sin κ), with κ = k − m, where m and h are the pocket's centre and half-width.
  This is a range-2 complex hopping. Its zeros are exactly k_L, k_R and its slopes are exactly v_L, v_R. So every
  quartic mismatch, including q4_min = 1.94e-2 (n2e4), 2.05e-4 (n2e6), 5.8e-4 (n3e9) and 2.8e-5 (n3e10), is the
  member's own.
* **Orbitals on the slow sector.** Each orbital i of the member is represented by
  D_i(x) = Σ_l [α_il f_{l,x} + β_il f_{l,x+1}], with α + β e^{ik_a} = u_a[i] at both points of leg l. So D_i carries
  exactly the member's Bloch amplitude at every Fermi point.
* **Interaction.** Every right-cell two-body monomial of H4 is mapped by c_{x+1,i} → D_i(x). These monomials are tier
  0, c01 n_R0 n_R1, and its partners. The left-cell monomials (≤ 4e-5 |T00|) and the cross-junction monomials
  (≤ 0.12 |T00|, against 6e7 and 7e16 for tier 0) are dropped. The lattice interaction has F² to (2F)⁴/4 terms on a
  two-cell window. Its Fermi-point vertex equals the member's right-cell vertex identically, and the full H4 vertex on
  the kept channels to 6e-9 (n = 2) and 3e-14 (n = 3) (smoke check, below).
* **Units and coupling.** Energies are in units of t¹²|T00| v̄, where v̄ is the mean |v_a|. The interaction carries
  t²/v̄, with t = √(λ/C), where C is the maximum dimensionless projected vertex per t² (nscaling Table 2). So λ is
  the one-loop dimensionless coupling, and λ_c^{1L} = 0.679 (n2e4), 0.075 (n2e6), 0.117 (n3e9) and 0.071 (n3e10).
* **Hartree–Fock.** By default (`--hf sub`) the first-order HF self-energy of the proxy interaction in the free leg
  Fermi seas is subtracted, so the Fermi points stay at the bare k_a to first order. This is the regime t < t_HF of
  [velocity_scaling](../d8_chiral_stability_20261211/velocity_scaling/README.md) claim 7, where the real HF residual
  is below q/4. The real HF shift involves the deep orbital-0 Hartree term, which the slow-sector proxy does not
  contain. So the proxy cannot test HF itself; it isolates the two-body (RG) question at fixed Fermi points.
* **Not included.** Deep-orbital fluctuations: the induced t⁴ vertex, and t_pert, which binds for n = 3. Also t¹⁵,
  and any structure of the real band away from the Fermi points. The proxy is a model of the slow sector. It is not
  the microscopic chain.

Where t_HF sits on the λ axis: λ_HF = C t_HF² = 0.013 (n2e4), 0.073 (n2e6), 5.5e-3 (n3e9) and 2.5e-3 (n3e10). For
n = 3, λ at t_pert is 8e-6.

## Observable and convergence criteria

The calculation is finite DMRG with tenpy 1.1.1 on open ladders of L cells (F·L sites, leg-fastest ordering), with
total N conserved. N is the free open-chain filling of each leg at μ = 0. The two-site engine runs with a mixer and
up to 30 sweeps per χ, stopping when ΔE/|E| < 1e-9 and ΔS < 1e-5. χ is the outer loop: every λ is done at each χ
before χ grows, and each λ keeps its own MPS.

* **Estimator.** Δc = 6 × slope of [S_DMRG(x) − S_free(x)] against ln[(2L/π) sin(πx/L)], over cell cuts x. Here
  S_free is the exact free entropy of the same ladder. The slope is the mean of the central windows 0.1, 0.2 and
  0.3, and the spread is reported. Then c = F + Δc. The raw `cfit.c_open` battery
  ([pipeline](../c_numerics_20261211/pipeline/README.md)) is also recorded. It is biased low for multi-pair open
  chains, so it is used as a cross-check only.
* **Controls.** λ = 0 DMRG at every (L, χ) measures the truncation bias. In the smoke run it reproduces the exact
  free entropies to 1.6e-4 at χ = 64.
* **Converged in χ** means trunc_err < 1e-6 at the largest χ, |Δc(χ_max) − Δc(χ_prev)| < 0.05, and
  |S_mid(χ_max) − S_mid(χ_prev)| < 0.01.
* **Verdict per λ.** "Keeps c = F" requires |Δc − Δc_control| < 0.25, converged, and no downward trend from L to 2L.
  "Loses modes" requires Δc ≲ −0.7, converged, with the deficit growing in L. Leg densities are recorded: a large
  transfer between legs means the Fermi points moved, which happens at strong coupling even with the HF counterterm.
* **Comparator.** For each λ the record carries the one-loop flow verdict, with `oneloop.size_L` cut at
  ℓ = ln(ΛL) and `oneloop.infinite` cut at ℓ_last + 1. Agreement or disagreement with one loop at the same L is the
  calibration this provides beyond the toy of `toy_calibration`.

What finite L can and cannot decide: 2π/q4_min is 3.2e2 cells for n2e4 and 3e4 or more for the others. Only n2e4
resolves its smallest mismatch at L = 96–192. For the others the ladders test the resonant (q → 0) problem up to
scale L, which is the stricter test. A gap with ξ > L is invisible, and at λ ≤ λ_HF one loop puts any gap far
beyond L. **So a "keeps c = F" verdict at λ ≤ λ_HF means no non-perturbative locking at scales ≤ L. It does not prove
gaplessness.** The informative rows are those at λ ~ λ_c^{1L} and above, where one loop says the flow runs away
within the system size. There the DMRG either confirms the runaway (Δc < 0) or shows that one loop is pessimistic or
optimistic.

## Ladder

| job | member | F | L (cells) | λ | χ | resources |
|---|---|---:|---:|---|---|---|
| `smoke.job.json` | all 4 checks; DMRG n2e4 L = 24 and n3e9 L = 16 | | | 0, 0.3 / 0, 0.03 | 32, 64 | 2 CPU, 4 G, 1 h |
| `n2e4_L96` | n2e4 | 2 | 96 | 0, 0.01, 0.03, 0.1, 0.3, 1 | 64, 128, 256 | 8 CPU, 24 G, 24 h short (budget 21 h) |
| `n2e4_L192` | n2e4 | 2 | 192 | same | 64 … 384 | 8 CPU, 24 G, 72 h medium (budget 68 h) |
| `n2e6_L96` | n2e6 | 2 | 96 | same | 64, 128, 256 | short |
| `n2e6_L192` | n2e6 | 2 | 192 | same | 64 … 384 | medium |
| `n3e9_L64` | n3e9 | 3 | 64 | 0, 0.005, 0.03, 0.1, 0.3 | 64, 128, 256 | short |
| `n3e9_L128` | n3e9 | 3 | 128 | same | 64 … 384 | medium |
| `n3e10_L64` | n3e10 | 3 | 64 | 0, 0.0025, 0.03, 0.1, 0.3 | 64, 128, 256 | short |
| `n3e10_L128` | n3e10 | 3 | 128 | same | 64 … 384 | medium |

The smallest nonzero λ is ≈ λ_HF of each member. The runtimes are extrapolated from the smoke run, which took
55–80 s per (λ, χ = 64) stage at 48 sites on 2 CPUs and was dominated by overhead. They are uncertain by a factor of
a few. The `--budget-h` guard stops starting new stages before the wall limit, and each stage is appended to the
JSONL as it completes. A time-out therefore loses only the running stage, and the χ-outer order still leaves a full
λ ladder at the largest χ that completed.

## Smoke run (validated)

Run `chiralc-smoke-20261211T150825Z`, Slurm 17964047, COMPLETED 0:0 in 8 min 36 s on 2 CPUs.
[results](../../runs/typhon/chiralc-smoke-20261211T150825Z/results/smoke.json)

| check | n2e4 | n2e6 | n3e9 | n3e10 |
|---|---|---|---|---|
| C (max dimensionless vertex per t², masked) vs nscaling `rg_*.json` | 11618181.5358 (rel. err. 0) | 7326027.5833 (0) | 4.781047803597e12 (0) | 4.357452497764e12 (0) |
| λ_c^{1L} recomputed (bisection as `rg_n.py`) | 0.6790496821919354 = rg json | – | – | – |
| lattice vertex vs member right-cell vertex (max rel.) | 1.4e-14 | 8e-16 | 2.5e-15 | 2.3e-15 |
| lattice vs full H4, moduli on kept channels | 6.1e-9 | 7.9e-9 | 3.2e-11 | 1.3e-13 |
| tenpy MPO vs explicit Jordan–Wigner ED, 3 cells, λ = 0 and 0.3 (sub and raw), max eigenvalue difference | 1.3e-14 | 1.3e-14 | 1.3e-13 | 1.4e-13 |
| both points of each leg on one band of h(k) | yes | yes | yes | yes |

DMRG (n2e4, L = 24): at λ = 0 and χ = 64 the DMRG entropies equal the exact free ladder entropies to 1.5e-4 (max
over cuts), with Δc = −0.002. At χ = 32, Δc = −0.24 (truncation). At λ = 0.3 the leg densities move from
0.667/0.083 to 0.627/0.123, which is strong coupling even with the HF counterterm. At L = 24 the fit spread is about
4, so L = 24 is only a plumbing test. For n3e9 at L = 16 and χ = 64, the λ = 0 control is still truncated (ΔS_mid =
−0.067), so F = 3 needs χ ≥ 256 at L = 64.

An earlier smoke (`chiralc-smoke-20261211T150526Z`) and a term-by-term diagnostic
(`chiralc-smoke-termwise-20261211T150722Z`) found an ED mismatch of 1.4e-6 at F = 3. It came from terms living
wholly in cell x+1, whose left-boundary occurrence tenpy includes and the explicit ED did not. Terms are now
translated to start at cell 0, so both include the same boundary occurrences; the bulk Hamiltonian is unchanged.
The first smoke (`chiralc-smoke-20261211T150027Z`) compared vertices with a different cell convention and is
superseded.

## Files

| file | what |
|---|---|
| `chiralc.py` | proxy construction, checks, DMRG ladder. It imports `d8_fragility_20261211/rg/{apply,fragility}.py` (Fermi data, vertex projection, one-loop flow) and `c_numerics_20261211/pipeline/cfit.py` (c_open), unchanged. |
| `jobs/*.job.json` | Typhon recipes: every local import and input is listed. |

Reproduce: from the repo root, run `python3 tools/typhon/typhon.py submit <run> contrib/typhon_chiral_c_20261211/jobs/<job>.job.json`,
then `fetch <run>`. Results land in `runs/typhon/<run>/results/` (`*.jsonl`: one meta line, then one line per (χ, λ)).

## Runs submitted 2026-12-11 (results pending)

| run | Slurm | state at submission |
|---|---:|---|
| chiralc-smoke-20261211T150825Z | 17964047 | COMPLETED 0:0 (validated smoke) |
| chiralc-n2e4_L96-20261211T151715Z | 17964083 | RUNNING |
| chiralc-n2e4_L192-20261211T151715Z | 17964084 | RUNNING |
| chiralc-n2e6_L96-20261211T151715Z | 17964085 | RUNNING |
| chiralc-n2e6_L192-20261211T151715Z | 17964087 | RUNNING |
| chiralc-n3e9_L64-20261211T151715Z | 17964088 | RUNNING |
| chiralc-n3e9_L128-20261211T151715Z | 17964090 | RUNNING |
| chiralc-n3e10_L64-20261211T151715Z | 17964091 | RUNNING |
| chiralc-n3e10_L128-20261211T151715Z | 17964092 | RUNNING |

Fetch with `python3 tools/typhon/typhon.py fetch <run>`. Each `results/<member>_L<L>.jsonl` has one meta line
(the proxy, its checks, and the per-t² proxy HF shift), then one line per (χ, λ) with c_est = F + Δc, dc_spread,
S_cells, trunc_err, leg densities and the one-loop verdicts.
