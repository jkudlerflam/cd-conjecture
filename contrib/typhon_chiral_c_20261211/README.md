# Typhon: does the interacting chiral d = 8 model keep c = F at small t? (n = 2, 3)

2026-12-11, results 2026-12-14. Claude Opus 5.5 for Sal Pace. **Status: all eight production ladders finished and
analysed ([Results](#results-2026-12-14)). Numerical, on a proxy model; most rows are undecided by the pre-registered
criteria. Adversarially reviewed 2026-12-15 ([adversary/README.md](adversary/README.md)): (a)–(c) stand with fixes, (d) weakened, (e) withdrawn. No human review.** Tags as in CONTRIBUTING: [exact] exact given the inputs, [numerical] DMRG or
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

The resources above are those of the first (cancelled) batch. The analysed v2 batch used 4 CPU with 4 G (short) or 8 G (medium); see [Runs](#runs). The smallest nonzero λ is ≈ λ_HF of each member. The runtimes are extrapolated from the smoke run, which took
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
| `analyse.py` | Pure-Python analysis of the v2 JSONL. It gives per-χ tables, the control subtraction, Δc_2L, the energy check, the README classification and the v1/v2 comparison (`--compact` prints the README table). |
| `resume_smoke.sh` | Interrupt-resume test of `--ckpt`. |

Reproduce: from the repo root, run `python3 tools/typhon/typhon.py submit <run> contrib/typhon_chiral_c_20261211/jobs/<job>.job.json`,
then `fetch <run>`. Results land in `runs/typhon/<run>/results/` (`*.jsonl`: one meta line, then one line per (χ, λ)).

## Runs

The first production batch (`*-20261211T151715Z`, 8 CPU and 24 G each) was cancelled by the user after about
1 h 20 min, when checkpointing was added. Its partial JSONL is kept and is superseded. The analysed batch is
`*-v2-20261211T163749Z`: 4 CPU and 4 G (short) or 8 G (medium), with `--ckpt`. The checkpoint/resume path was first
checked by `chiralc-resume-smoke-20261211T163036Z` (Slurm 17964360, `resume_smoke.sh`). States are from `sacct`,
checked 2026-12-14.

| run | Slurm | state | elapsed | node |
|---|---:|---|---:|---|
| chiralc-smoke-20261211T150825Z | 17964047 | COMPLETED 0:0 (validated smoke) | 0:08:36 | |
| chiralc-{n2e4_L96, n2e4_L192, n2e6_L96, n2e6_L192, n3e9_L64, n3e9_L128, n3e10_L64, n3e10_L128}-20261211T151715Z | 17964083, 84, 85, 87, 88, 90, 91, 92 | CANCELLED (superseded v1, partial) | ≈ 1:20 | |
| chiralc-n2e4_L96-v2-20261211T163749Z | 17964370 | COMPLETED 0:0 | 3:01:38 | typhon-node1 |
| chiralc-n2e4_L192-v2-20261211T163749Z | 17964369 | COMPLETED 0:0 | 10:54:48 | typhon-node1 |
| chiralc-n2e6_L96-v2-20261211T163749Z | 17964372 | COMPLETED 0:0 | 2:43:05 | typhon-node1 |
| chiralc-n2e6_L192-v2-20261211T163749Z | 17964371 | COMPLETED 0:0 | 13:07:18 | typhon-node1 |
| chiralc-n3e9_L64-v2-20261211T163749Z | 17964376 | COMPLETED 0:0 | 4:24:25 | typhon-node6 |
| chiralc-n3e9_L128-v2-20261211T163749Z | 17964375 | COMPLETED 0:0 | 18:13:32 | typhon-node6 |
| chiralc-n3e10_L64-v2-20261211T163749Z | 17964374 | COMPLETED 0:0 | 4:40:00 | typhon-node6 |
| chiralc-n3e10_L128-v2-20261211T163749Z | 17964373 | COMPLETED 0:0 | 18:10:27 | typhon-node6 |

Every v2 ladder completed all its (λ, χ) stages within budget. The χ values were 64, 128 and 256 at L = 96 (n = 2)
or L = 64 (n = 3), and up to 384 at 2L. The results are in `runs/typhon/<run>/results/<member>_L<L>.jsonl`. Each file
has one meta line, then one line per (χ, λ), which records c_est = F + Δc, dc_spread, S_cells, trunc_err, the leg
densities, the energy and the one-loop verdicts.

## Results (2026-12-14)

The analysis script is `python3 contrib/typhon_chiral_c_20261211/analyse.py`. It is pure Python and reads the v2
JSONL. It prints the full per-χ table, the classifications and the v1/v2 check. `analyse.py --compact` prints the
table below.

### What the data look like overall [numerical]

1. **The λ = 0 control is not χ-converged at any L.** It should give Δc = 0 exactly. At χ_max it gives the following.

   | member | Δc at L | Δc at 2L |
   |---|---:|---:|
   | n2e4 | −0.05 (L = 96) | −0.17 (L = 192) |
   | n2e6 | −0.11 (L = 96) | −0.32 (L = 192) |
   | n3e9 | −1.20 (L = 64) | −2.12 (L = 128) |
   | n3e10 | −1.32 (L = 64) | −2.00 (L = 128) |

   At 2L, Δc still rises by 0.26 to 0.47 per χ step. For F = 3 the control also fails trunc_err < 1e-6, with values
   from 1.4e-6 to 2.5e-6. Almost every stage stopped at the 30-sweep cap (recorded `sweeps` = 31), not at the ΔE/ΔS
   stopping test. So the raw "converged in χ" criterion fails for every weak- and intermediate-coupling row. Only
   low-entanglement strong-coupling states meet it: n2e4 at λ = 1, n2e6 at λ = 0.3 and 1, and n3e10 at λ = 0.3.
2. **Control subtraction.** Each λ > 0 is compared with the control at the same (L, χ), through Δc − Δc₀ and
   ΔS_mid − ΔS₀. This assumes the truncation bias is the same with and without the interaction. That is plausible
   only while the state stays close to the free one. A subtracted quantity is called "χ-stable" if it changes by less
   than 0.05 (Δc) or 0.01 (ΔS_mid) between the two largest χ.
3. **Second estimator.** The analysis also uses the two-size midpoint estimator
   Δc_2L = 6 [ΔS_mid(2L) − ΔS_mid(L)] / ln 2, raw and control-subtracted. An L-independent shift of ΔS cancels in it.
   Moved Fermi points shift S_free in this way. It is evaluated at (χ_max(L), χ_max(2L)) and at the previous pair; the
   difference between the two measures how stable it is in χ.
   (Corrected after adversary.) The midpoint-only version has a finite-size bias of its own: on the exact free
   ladders it returns 2.39 (n2e4), 1.76 (n2e6), 3.26 (n3e9) and 3.21 (n3e10) instead of F. Subtracting S_free removes
   this bias only while the oscillating part of S is the free one, that is, at the bare Fermi points. A version that
   uses every cut, 6/ln 2 times the mean of ΔS_{2L}(2x) − ΔS_L(x) over x in [L/4, 3L/4], is less sensitive to the
   midpoint. See [adversary](adversary/README.md).
4. **Reproducibility.** The cancelled v1 stages can be compared with v2 at the same (L, λ, χ).
   * For n = 2 at λ ≤ 0.1 they agree to |ΔE| ≤ 3e-4 and |Δ(Δc)| ≤ 0.01.
   * For n = 3 at χ = 64, which is far from converged, they differ by up to ΔE = 1.4e-2 and Δ(Δc) = 0.25, even at
     λ ≤ 0.005.
   * At strong coupling, two cold starts can land in different states. For n2e6 at L = 192, λ = 0.3 and χ = 64, the
     energies agree to 4e-5 but Δc differs by 3.7. The energies differ by 0.34 for n3e10 (L = 64, λ = 0.1, χ = 64) and
     by 0.11 for n3e9 (L = 64, λ = 0.3, χ = 64).
5. **Energy sanity.** E(2L) − 2E(L) at χ_max is approximately minus the boundary energy. For every control it lies
   between −0.29 and −0.37. For every other row, apart from the three below, it lies between −0.31 and −0.92. It is
   **positive** for n2e4 at λ = 1 (+0.77), n2e6 at λ = 0.3 (+0.24) and n2e6 at λ = 1 (+4.0). In the last case E/L is
   0.02 higher at L = 192 than at L = 96. In these three cases the 2L state may not be the continuation of the L
   state: it may contain a domain wall, or be metastable from the cold product start. (Corrected after adversary.)
   The flag is not diagnostic on its own. Its value is minus the boundary energy, and the boundary energy can depend
   on λ: the bulk HF counterterm is not matched at the edges. With only two sizes the two cannot be separated. The
   flag also misses smaller problems: the normal rows already span −0.31 to −0.92, and it did not flag the n3e10
   (L = 128, λ = 0.1) state change. Only the n2e6 λ = 1 value (+4.0, and still +4 for the χ = 64 state at L = 192,
   whose midpoint entropy equals the L = 96 value) is strong evidence of a defect.

### Table: two largest χ per (member, λ, L)

The flags are as follows.

* `t`: trunc_err(χ_max) < 1e-6.
* `c`: |Δc(χ_max) − Δc(χ_prev)| < 0.05.
* `S`: |S_mid(χ_max) − S_mid(χ_prev)| < 0.01.
* `¬` marks a failed test.
* `sub:` gives the c and S tests for the control-subtracted quantities.

The window spread follows each Δc. At λ = 0 the leg densities are the free fillings. The one-loop columns read
`reason@l_end` for the size-L cut and for the infinite cut. `lmax` means no runaway before the cut; `strong` means
runaway at l_end.

| member | λ | λ/λ_HF | λ/λ_c^1L | L | χ | Δc | Δc−Δc₀ | ΔS_mid−ΔS₀ (χ_max) | trunc (χ_max) | flags | leg densities | one loop size_L / ∞ |
|---|---:|---:|---:|---:|---|---|---|---:|---:|---|---|---|
| n2e4 | 0 | 0 | 0 | 96 | 128→256 | -0.37→-0.05 (±0.02) | control | -0.006 (ΔS_mid) | 2.8e-08 | t¬c¬S | 0.667/0.083 | - |
| n2e4 | 0 | 0 | 0 | 192 | 256→384 | -0.43→-0.17 (±0.05) | control | -0.021 (ΔS_mid) | 2.5e-08 | t¬c¬S | 0.661/0.078 | - |
| n2e4 | 0.01 | 0.77 | 0.015 | 96 | 128→256 | -0.41→-0.06 (±0.02) | -0.04→-0.01 | +0.001 | 5.0e-08 | t¬c¬S sub:cS | 0.667/0.083 | lmax@2.26/lmax@2.65 |
| n2e4 | 0.01 | 0.77 | 0.015 | 192 | 256→384 | -0.48→-0.21 (±0.06) | -0.06→-0.04 | -0.002 | 4.1e-08 | t¬c¬S sub:cS | 0.661/0.078 | lmax@2.95/lmax@2.65 |
| n2e4 | 0.03 | 2.3 | 0.044 | 96 | 128→256 | -0.51→-0.09 (±0.02) | -0.14→-0.04 | +0.006 | 8.3e-08 | t¬c¬S sub:¬c¬S | 0.666/0.084 | lmax@2.26/lmax@2.65 |
| n2e4 | 0.03 | 2.3 | 0.044 | 192 | 256→384 | -0.60→-0.28 (±0.08) | -0.17→-0.11 | -0.005 | 6.7e-08 | t¬c¬S sub:¬c¬S | 0.661/0.078 | lmax@2.95/lmax@2.65 |
| n2e4 | 0.1 | 7.7 | 0.15 | 96 | 128→256 | -0.77→-0.16 (±0.04) | -0.40→-0.11 | +0.044 | 2.4e-07 | t¬c¬S sub:¬c¬S | 0.663/0.087 | lmax@2.26/lmax@2.65 |
| n2e4 | 0.1 | 7.7 | 0.15 | 192 | 256→384 | -0.88→-0.47 (±0.12) | -0.45→-0.30 | +0.003 | 1.6e-07 | t¬c¬S sub:¬c¬S | 0.659/0.081 | lmax@2.95/lmax@2.65 |
| n2e4 | 0.3 | 23 | 0.44 | 96 | 128→256 | -0.85→-0.53 (±0.31) | -0.47→-0.48 | -0.143 | 1.8e-07 | t¬c¬S sub:cS | 0.632/0.118 | lmax@2.26/lmax@2.65 |
| n2e4 | 0.3 | 23 | 0.44 | 192 | 256→384 | -1.16→-0.98 (±0.11) | -0.74→-0.80 | -0.264 | 9.9e-08 | t¬c¬S sub:¬cS | 0.630/0.110 | lmax@2.95/lmax@2.65 |
| n2e4 | 1 | 77 | 1.5 | 96 | 128→256 | -0.70→-0.69 (±0.43) | -0.33→-0.64 | -0.458 | 5.4e-10 | tcS sub:¬c¬S | 0.476/0.274 | strong@0.02/strong@0.02 |
| n2e4 | 1 | 77 | 1.5 | 192 | 256→384 | -0.95→-0.94 (±0.10) | -0.52→-0.77 | -0.570 | 3.5e-10 | tcS sub:¬c¬S | 0.471/0.269 | strong@0.02/strong@0.02 |
| n2e6 | 0 | 0 | 0 | 96 | 128→256 | -0.58→-0.11 (±0.03) | control | -0.014 (ΔS_mid) | 2.5e-07 | t¬c¬S | 0.740/0.260 | - |
| n2e6 | 0 | 0 | 0 | 192 | 256→384 | -0.68→-0.32 (±0.08) | control | -0.043 (ΔS_mid) | 2.1e-07 | t¬c¬S | 0.740/0.255 | - |
| n2e6 | 0.01 | 0.14 | 0.13 | 96 | 128→256 | -0.57→-0.12 (±0.03) | +0.01→-0.01 | -0.001 | 3.4e-07 | t¬c¬S sub:cS | 0.740/0.260 | lmax@2.26/lmax@7.20 |
| n2e6 | 0.01 | 0.14 | 0.13 | 192 | 256→384 | -0.66→-0.30 (±0.08) | +0.02→+0.01 | +0.003 | 2.8e-07 | t¬c¬S sub:cS | 0.740/0.255 | lmax@2.95/lmax@7.20 |
| n2e6 | 0.03 | 0.41 | 0.4 | 96 | 128→256 | -0.65→-0.15 (±0.04) | -0.06→-0.04 | -0.010 | 4.9e-07 | t¬c¬S sub:cS | 0.739/0.261 | lmax@2.26/lmax@7.20 |
| n2e6 | 0.03 | 0.41 | 0.4 | 192 | 256→384 | -0.69→-0.31 (±0.09) | -0.01→+0.01 | +0.007 | 3.8e-07 | t¬c¬S sub:cS | 0.739/0.256 | lmax@2.95/lmax@7.20 |
| n2e6 | 0.1 | 1.4 | 1.3 | 96 | 128→256 | -1.02→-0.64 (±0.06) | -0.44→-0.53 | -0.283 | 3.5e-07 | t¬c¬S sub:¬cS | 0.734/0.266 | lmax@2.26/strong@4.54 |
| n2e6 | 0.1 | 1.4 | 1.3 | 192 | 256→384 | +0.68→+0.96 (±0.30) | +1.35→+1.28 | +0.022 | 5.3e-07 | t¬c¬S sub:¬c¬S | 0.731/0.264 | lmax@2.95/strong@4.54 |
| n2e6 | 0.3 | 4.1 | 4 | 96 | 128→256 | -1.74→-1.74 (±0.07) | -1.16→-1.63 | -1.158 | 1.9e-10 | tcS sub:¬c¬S | 0.674/0.326 | strong@1.18/strong@1.18 |
| n2e6 | 0.3 | 4.1 | 4 | 192 | 256→384 | +8.01→+7.97 (±3.81) | +8.69→+8.29 | -0.256 | 1.2e-08 | tcS sub:¬c¬S | 0.672/0.323 | strong@1.18/strong@1.18 |
| n2e6 | 1 | 14 | 13 | 96 | 128→256 | -1.87→-1.87 (±0.08) | -1.29→-1.76 | -1.455 | 1.7e-14 | tcS sub:¬c¬S | 0.569/0.431 | strong@0.02/strong@0.02 |
| n2e6 | 1 | 14 | 13 | 192 | 256→384 | +5.52→+5.45 (±2.58) | +6.20→+5.76 | -0.800 | 5.9e-11 | t¬cS sub:¬c¬S | 0.569/0.426 | strong@0.02/strong@0.02 |
| n3e9 | 0 | 0 | 0 | 64 | 128→256 | -2.40→-1.20 (±0.35) | control | -0.157 (ΔS_mid) | 2.5e-06 | ¬t¬c¬S | 0.875/0.484/0.109 | - |
| n3e9 | 0 | 0 | 0 | 128 | 256→384 | -2.59→-2.12 (±0.41) | control | -0.323 (ΔS_mid) | 1.4e-06 | ¬t¬c¬S | 0.867/0.492/0.117 | - |
| n3e9 | 0.005 | 0.91 | 0.043 | 64 | 128→256 | -2.40→-1.28 (±0.34) | -0.00→-0.08 | -0.016 | 2.7e-06 | ¬t¬c¬S sub:¬cS | 0.875/0.484/0.109 | lmax@1.86/lmax@6.20 |
| n3e9 | 0.005 | 0.91 | 0.043 | 128 | 256→384 | -2.62→-2.24 (±0.44) | -0.03→-0.12 | -0.023 | 1.8e-06 | ¬t¬c¬S sub:¬cS | 0.867/0.492/0.117 | lmax@2.55/lmax@6.20 |
| n3e9 | 0.03 | 5.5 | 0.26 | 64 | 128→256 | -2.68→-1.71 (±0.36) | -0.28→-0.51 | -0.108 | 6.0e-06 | ¬t¬c¬S sub:¬c¬S | 0.867/0.485/0.118 | lmax@1.86/lmax@6.20 |
| n3e9 | 0.03 | 5.5 | 0.26 | 128 | 256→384 | -3.06→-2.79 (±0.50) | -0.47→-0.67 | -0.164 | 3.6e-06 | ¬t¬c¬S sub:¬cS | 0.863/0.492/0.122 | lmax@2.55/lmax@6.20 |
| n3e9 | 0.1 | 18 | 0.85 | 64 | 128→256 | -3.03→-2.54 (±0.55) | -0.63→-1.34 | -0.604 | 4.1e-06 | ¬t¬c¬S sub:¬c¬S | 0.819/0.470/0.180 | lmax@1.86/lmax@6.20 |
| n3e9 | 0.1 | 18 | 0.85 | 128 | 256→384 | -2.10→-1.96 (±1.01) | +0.49→+0.17 | -0.643 | 2.3e-06 | ¬t¬c¬S sub:¬c¬S | 0.818/0.477/0.181 | lmax@2.55/lmax@6.20 |
| n3e9 | 0.3 | 55 | 2.6 | 64 | 128→256 | +1.63→-3.97 (±0.86) | +4.03→-2.77 | -1.160 | 1.9e-07 | t¬c¬S sub:¬c¬S | 0.632/0.474/0.363 | strong@1.37/strong@1.37 |
| n3e9 | 0.3 | 55 | 2.6 | 128 | 256→384 | -5.40→-4.40 (±1.38) | -2.81→-2.28 | -1.237 | 7.9e-08 | t¬c¬S sub:¬c¬S | 0.625/0.492/0.359 | strong@1.37/strong@1.37 |
| n3e10 | 0 | 0 | 0 | 64 | 128→256 | -2.39→-1.32 (±0.43) | control | -0.197 (ΔS_mid) | 2.2e-06 | ¬t¬c¬S | 0.875/0.500/0.125 | - |
| n3e10 | 0 | 0 | 0 | 128 | 256→384 | -2.40→-2.00 (±0.24) | control | -0.380 (ΔS_mid) | 1.8e-06 | ¬t¬c¬S | 0.875/0.500/0.125 | - |
| n3e10 | 0.0025 | 1 | 0.035 | 64 | 128→256 | -2.39→-1.34 (±0.43) | -0.00→-0.02 | -0.006 | 2.8e-06 | ¬t¬c¬S sub:cS | 0.875/0.500/0.125 | lmax@1.86/lmax@9.20 |
| n3e10 | 0.0025 | 1 | 0.035 | 128 | 256→384 | -2.40→-2.03 (±0.24) | +0.00→-0.03 | -0.010 | 1.9e-06 | ¬t¬c¬S sub:cS | 0.875/0.500/0.125 | lmax@2.55/lmax@9.20 |
| n3e10 | 0.03 | 12 | 0.42 | 64 | 128→256 | -2.90→-1.95 (±0.53) | -0.51→-0.62 | -0.131 | 6.2e-06 | ¬t¬c¬S sub:¬c¬S | 0.871/0.500/0.129 | lmax@1.86/lmax@9.20 |
| n3e10 | 0.03 | 12 | 0.42 | 128 | 256→384 | -2.57→-2.72 (±0.39) | -0.16→-0.72 | -0.128 | 3.8e-06 | ¬t¬c¬S sub:¬c¬S | 0.868/0.500/0.132 | lmax@2.55/lmax@9.20 |
| n3e10 | 0.1 | 40 | 1.4 | 64 | 128→256 | -2.24→-2.05 (±0.64) | +0.15→-0.73 | -0.762 | 1.5e-06 | ¬t¬c¬S sub:¬c¬S | 0.808/0.500/0.191 | lmax@1.86/strong@4.49 |
| n3e10 | 0.1 | 40 | 1.4 | 128 | 256→384 | -6.33→-2.97 (±0.30) | -3.93→-0.97 | -0.921 | 6.6e-07 | t¬c¬S sub:¬c¬S | 0.807/0.500/0.192 | lmax@2.55/strong@4.49 |
| n3e10 | 0.3 | 1.2e+02 | 4.2 | 64 | 128→256 | -2.34→-2.34 (±0.78) | +0.05→-1.02 | -1.391 | 5.8e-09 | tcS sub:¬c¬S | 0.622/0.500/0.378 | strong@1.18/strong@1.18 |
| n3e10 | 0.3 | 1.2e+02 | 4.2 | 128 | 256→384 | -3.03→-3.03 (±0.24) | -0.62→-1.03 | -1.578 | 6.9e-10 | tcS sub:¬c¬S | 0.622/0.500/0.378 | strong@1.18/strong@1.18 |

### Classification per (member, λ) [numerical]

The README criteria use the raw estimator at χ_max of both L. "Δc ≲ −0.7" is read with a tolerance of 0.05. The
control-subtracted reading is listed alongside it. **It is not a pre-registered criterion.**

| member | λ | λ/λ_HF | λ/λ_c^1L | one loop (size L / ∞) | README verdict | control-subtracted reading |
|---|---:|---:|---:|---|---|---|
| n2e4 | 0.01 | 0.77 | 0.015 | none / none | undecided (control not χ-converged) | Δc−Δc₀ −0.01 → −0.04, χ-stable; Δc_2L −0.03. Consistent with c = F up to L = 192. |
| n2e4 | 0.03 | 2.3 | 0.044 | none / none | undecided | −0.04 → −0.11, not χ-stable (moves toward 0 with χ); Δc_2L −0.10 |
| n2e4 | 0.1 | 7.7 | 0.15 | none / none | undecided | −0.11 → −0.30. At 2L it moves toward 0 with χ (−0.45 → −0.30). ΔS_mid−ΔS₀ is +0.04 and +0.003. Δc_2L −0.35 (−0.13 at χ_prev). |
| n2e4 | 0.3 | 23 | 0.44 | none / none | undecided (raw Δc −0.53 → −0.98, not χ-converged) | −0.48 → −0.80. ΔS_mid−ΔS₀ goes −0.14 → −0.26 and is χ-stable to 0.003 at 2L. Δc_2L −1.05 (−0.97 at χ_prev). Leg fillings moved by about 0.03. (Corrected after adversary.) The all-cut two-size estimator gives −0.55 to −0.60. An adversary run at L = 144 gives ΔS_mid−ΔS₀ = +0.17 and Δc−Δc₀ = +2.2, so the signal is not monotone in L. **Undecided**, not "leans toward losing one mode". |
| n2e4 | 1 | 77 | 1.5 | runaway at l = 0.02 / same | **loses modes** (raw converged, −0.69 → −0.94, so c ≈ 1.06 at L = 192) | Raw Δc_2L −1.10, χ-stable. Energy flag: E(2L) − 2E(L) = +0.77. Fermi points far from the bare ones (legs 0.47/0.27 against 0.66/0.08). |
| n2e6 | 0.01 | 0.14 | 0.13 | none / none | undecided (control not χ-converged) | −0.01 → +0.01, χ-stable; Δc_2L +0.04. Consistent with c = F up to L = 192. |
| n2e6 | 0.03 | 0.41 | 0.40 | none / none | undecided (control not χ-converged) | −0.04 → +0.01, χ-stable; Δc_2L +0.15. Consistent with c = F up to L = 192. |
| n2e6 | 0.1 | 1.4 | 1.3 | none / runaway at 4.54 | undecided | At L = 96: −0.53, ΔS_mid−ΔS₀ −0.28, χ-stable. At L = 192: +1.28, ΔS_mid−ΔS₀ +0.02. The two contradict each other, and Δc_2L = +2.6 is unphysical. |
| n2e6 | 0.3 | 4.1 | 4.0 | runaway at 1.18 / same | undecided (the L = 192 estimator fails: Δc +8 ± 3.8) | At L = 96 alone: converged, Δc = −1.74 ± 0.07, so c ≈ 0.26. Energy flag +0.24 at 2L. |
| n2e6 | 1 | 14 | 13 | runaway at 0.02 / same | undecided (the L = 192 estimator fails: Δc +5.5 ± 2.6) | At L = 96 alone: converged, Δc = −1.87 ± 0.08, so c ≈ 0.13. Energy flag +4.0 at 2L. |
| n3e9 | 0.005 | 0.91 | 0.043 | none / none | undecided (control Δc −1.2 and −2.1) | −0.08 → −0.12, not χ-stable. ΔS_mid−ΔS₀ −0.016 and −0.023. Δc_2L −0.05. |
| n3e9 | 0.03 | 5.5 | 0.26 | none / none | undecided | −0.51 → −0.67; Δc_2L −0.48 (−0.36 at χ_prev) |
| n3e9 | 0.1 | 18 | 0.85 | none / none | undecided | −1.34 → +0.17, while ΔS_mid−ΔS₀ is −0.60 and −0.64. The two do not agree. |
| n3e9 | 0.3 | 55 | 2.6 | runaway at 1.37 / same | undecided | −2.77 → −2.28, with a spread of up to 1.4. Subtracted Δc_2L −0.67 at χ_max and −5.9 at χ_prev. Not converged. |
| n3e10 | 0.0025 | 1.0 | 0.035 | none / none | undecided (control Δc −1.3 and −2.0) | −0.02 → −0.03, χ-stable; Δc_2L −0.03. Consistent with c = F up to L = 128. |
| n3e10 | 0.03 | 12 | 0.42 | none / none | undecided | The slope estimator gives −0.62 → −0.72, not χ-stable. But Δc_2L = +0.02 and ΔS_mid−ΔS₀ ≈ −0.13 at both L. The estimators disagree. |
| n3e10 | 0.1 | 40 | 1.4 | none / runaway at 4.49 | undecided | −0.73 → −0.97. At L = 128 the state changed between χ = 256 and 384: E dropped by 0.22 and the leg densities moved. |
| n3e10 | 0.3 | 120 | 4.2 | runaway at 1.18 / same | **loses modes** (raw converged, −2.34 → −3.03, so c ≈ 0) | Raw Δc_2L −3.2, χ-stable. ΔS_mid saturates, so the state is gapped on the ladder. No energy flag. Legs 0.62/0.50/0.38 against 0.875/0.5/0.125. |

### What is and is not established

* [numerical] **No (member, λ) qualifies as "keeps c = F"** under the pre-registered criteria. (Corrected after
  adversary.) The reason is that the weak-coupling rows themselves fail the χ-convergence test. For the rows at
  λ ≲ λ_HF, at 2L, Δc still moves by 0.27 to 0.38 and S_mid by 0.04 to 0.15 between χ = 256 and 384. The λ = 0 control fails in the same way, which shows
  that this is truncation and not interaction.
* [numerical] Two rows qualify as **"loses modes"**. One is n2e4 at λ = 1, with c ≈ 1 at L = 192 and a
  boundary-energy flag. The other is n3e10 at λ = 0.3, with c ≈ 0. Both lie above λ_c^{1L}, where one loop runs away
  within the system size. So they agree with one loop [heuristic RG] in the regime where agreement was expected. (Corrected after
  adversary.) For n2e4 at λ = 1, c ≈ 1 depends on the estimator. Using raw S, with no S_free subtraction, the all-cut
  two-size estimate is c = 1.00 and the midpoint-only estimate is 1.29. Both are χ-converged. The energy flag
  (+0.77) leaves open whether the L = 192 state continues the L = 96 state. So this is "loses about one mode, at
  moved Fermi points". The n3e10 value is robust: S_mid is identical at L = 64 and 128 (0.984).
* [numerical] For n2e6 at λ = 0.3 and 1, the L = 96 ladder alone is converged and nearly gapped. Its midpoint
  entropy is flat in χ, at 0.85 and 0.55. (Corrected after adversary.) The slope fits Δc = −1.74 and −1.87 come from a
  single L. For a gapped state they measure saturation, not a central charge, so "c ≈ 0.26 and 0.13" is not a c
  value. This also agrees with the one-loop runaway. At λ ≥ 0.1 the L = 192 ladders did not reach a usable state. The
  estimator fails, the energy flag is positive, and two cold starts land in different states. No L trend can be
  quoted there.
* [numerical; control-subtracted, not a pre-registered criterion] At λ ≈ λ_HF or below, every member stays within 0.12
  of the λ = 0 control at both L. These rows are n2e4 at 0.01, n2e6 at 0.01 and 0.03, n3e9 at 0.005, and n3e10 at
  0.0025. For n2e4, n2e6 and n3e10 the difference is also χ-stable, and Δc_2L is within 0.15 of 0. So nothing shows
  mode loss up to L = 192 (n = 2) or L = 128 (n = 3) at the couplings of the real members' t < t_HF regime. This does
  not prove gaplessness. One loop puts any gap far beyond L at these couplings, and the ladders cannot see ξ > L.
  (Corrected after adversary.) For n = 3 the effective length scale is well below L = 128. At fixed χ = 256 the
  control's S_mid grows by only 0.04 (n3e10) and 0.10 (n3e9) from L = 64 to 128, where the free ladder grows by
  0.37 and 0.38. The quoted Δc_2L pairs
  χ = 256 at L with χ = 384 at 2L, and even that captures only about half of the free growth. So a mode loss on
  scales between the χ-limited correlation length and L would be hidden in both the row and the control. For n = 2
  the χ_max pair captures 95% (n2e4) and 85% (n2e6) of the free growth. At these couplings a null result is also the
  expected one, since one loop has the coupling barely flowing up to L. So the test has little power to discriminate
  here.
* (Corrected after adversary; this replaces the earlier "suggestive one-mode loss" item.) At n2e4, λ = 0.3
  (0.44 λ_c^{1L}), one loop finds no runaway at either cut. The subtracted midpoint entropy ΔS_mid − ΔS₀ is −0.143
  at L = 96 and −0.264 at L = 192, and it is χ-stable. The drop of 0.12 is close to (1/6) ln 2 = 0.116, which is the
  value for one lost mode. That closeness does not survive two checks.
  * The match depends on using the single midpoint cut. Averaging over ±3 cells gives Δc_2L = −0.70. The all-cut
    version, which uses ΔS_{2L}(2x) − ΔS_L(x) for x in [L/4, 3L/4], gives −0.55 to −0.60 for every χ pair.
  * A third size does not lie on a log. Adversary run `chiralc-adv-n2e4_L144-20261214T204027Z` (Slurm 18057804,
    COMPLETED 0:0) used χ = 128, 256 and 384. At L = 144 and χ = 384 it gives ΔS_mid − ΔS₀ = +0.17, with +0.14 at
    χ = 256, and a subtracted slope of Δc − Δc₀ = +2.2. The control there is nearly converged, with Δc₀ = −0.07. The
    raw S_mid is 2.14 at L = 144, against 1.67 at L = 96 and 1.81 at L = 192. E(144) lies 0.015 above the
    interpolation between L = 96 and 192, against 0.002 for the control. So either the L = 144 state is a different,
    metastable state, or the L-dependence at this coupling is dominated by commensurability effects. With leg-1
    filling 0.11–0.12, the leg holds only 11–21 particles.
  Either way, the two-size drop cannot be read as a central-charge change. This row is **undecided**. The statement
  that the DMRG is more pessimistic than one loop at intermediate coupling is withdrawn. This coupling is λ = 23 λ_HF,
  outside the real member's t < t_HF regime.
* The intermediate couplings remain **undecided**: n2e4 at 0.03–0.1, n3e9 at 0.03–0.1, n3e10 at 0.03–0.1, and n2e6 at
  0.1. For each, either the estimators disagree or the subtracted value still moves with χ.
* Some limits apply to every row.
  * This is the leg proxy, not the microscopic d = 8 chain. It has no deep orbitals, no induced t⁴ vertex, no t_pert
    (which binds for n = 3), no t¹⁵, and no band structure away from the Fermi points.
  * The HF counterterm is first order. The real HF shift, which includes the deep Hartree term, is not in the
    proxy. Every row with λ ≫ λ_HF moves the leg fillings, so its Fermi points are not the member's.
  * L lies below the resonance scale 2π/q4_min for every member. The closest is n2e4, with 2π/q ≈ 320 cells against
    L = 96–192. So these ladders test the resonant q → 0 problem up to scale L.
  * For the F = 3 ladders at L = 128, the control alone needs χ well above 384.
* Not established:
  * c = F at any λ > 0 for any member in the thermodynamic limit;
  * any statement about the actual chiral d = 8 chain;
  * any λ at which n3e9 loses modes.

### Possible next steps (not run)

* Run χ = 512–768 at 2L for the λ = 0 control and the λ ≈ λ_HF rows. That would turn the subtracted readings into
  pre-registered verdicts. The n = 3 rows need the most χ.
* Warm-start the L = 192 strong-coupling states from the converged L = 96 states tiled to L = 192, or use several cold
  seeds. That would remove the domain-wall and metastability flags.
* For n2e4 at λ = 0.3, add λ = 0.15 and 0.2 with a self-consistent HF counterterm. That would separate a genuine
  intermediate-coupling instability from Fermi-point drift.
