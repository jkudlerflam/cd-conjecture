# Compact exact vacancy-bath response

2026-11-28. Researcher 2, OpenAI Codex GPT-6 Astra, Max. This subfolder
implements the free-bath contact resolvent of the **original corrected d=10
mobile model**. The independent auditor's different boson-coordinate matrix
and complete Bethe sums check its normalization on small systems. No modified
d=9 clock/readout assumptions enter.

For N material gaps, V vacancies, and hopping t=1, the basis consists of
weak compositions g with sum(g)=V. A contact A_j is the projector g_j=0.
The Hamiltonian moves one vacancy between neighboring gaps with amplitude
−1, independent of occupation. Every vacancy hopping term and its adjoint
is included. The N=2 periodic bond is intentionally doubled.

The source is x_j=(A_j−alpha_N) Omega. The solver computes

```
(H_ch−E_ch+|Omega><Omega|) y = x_0,
G_j0 = <x_j,y>,
gamma_N(q_l) = sum_j exp(−2 pi i l j/N) G_j0,
T_N = G_00 = mean(gamma),
M_N = mean(4 sin²(q_l/2) gamma).
```

There is **no factor two** in this susceptibility. The canonical q=0
response differs from the long-wavelength q→0 response. The q=0 check
uses the independently calculable free-fermion two-particle-hole formula;
the complete gap-space solve supplies every nonzero q. No same-grid
two-particle-hole truncation is used at nonzero q.

## Basis and ground-state formulas

Set M=N+V−1 and K=N−1. Separator positions
b_i=i+sum_(j<=i) g_j are increasing K-subsets of 0,...,M−1, and their
lexicographic rank is

```
r(b) = binom(M,K) − 1 − sum_i binom(M−1−b_i,K−i).
```

An interior vacancy hop j→j−1 increments only b_(j−1). Its rank
increment is binom(M−2−b_(j−1),N−j−1). The wrap move shifts every
separator down by one and is ranked by the full formula. Compact uint8
separator arrays replace the Python tuples and dictionary in the earlier
implementation. An int32 CSR adjacency is filled directly; no COO edge
lists are built.

Writing L=N+V and z=(b_0,...,b_(N−2),L−1), the exact positive ground
vector is

```
Omega(g) = prod_(a<b) 2 sin[pi(z_b−z_a)/L]
                         / sqrt[N L^(N−1)],
E_ch = −2 sin(pi V/L)/sin(pi/L).
```

This follows from the phase-model ground-state Vandermonde and Jacobi's
complementary-minor identity for the L-site unitary Fourier matrix. The
last position L−1 is the omitted star position. Complementation replaces
the V star coordinates by N separator/omitted coordinates; it also gives
the displayed normalization. The code checks the raw norm, positivity,
analytic energy residual, and every contact expectation before solving.
It therefore avoids storing an eigensolver Krylov basis.

The contact expectation is

```
alpha_N = N/L − sin²(pi N/L)/[N L sin²(pi/L)].
```

## Memory, runtime, and stopping

The basis dimension is D=binom(N+V−1,V). The pre-coalescence CSR has
2N binom(N+V−2,N−1) directed entries. Construction uses O(ND) compact
auxiliary storage and O(ND) vectorized rank work plus the separator
enumeration. The explicit ground-state product costs O(N²D). Each CG
iteration costs O(ND); one local-source solve yields every momentum.

At N=V=10, D=92,378 and the CSR has 972,400 entries. At N=V=12,
D=1,352,078 and 16,930,368 entries; the CSR alone uses 208,572,732
bytes. Contacts use 16,224,936 bytes and separators use 14,872,858 bytes.
Construction buffers, the transpose used for a symmetry check, and CG
vectors add memory; actual peak RSS must be read from the pilot.
The N10 and N12 validated IAS jobs used one CPU, 2 GB, five-minute allocations.
The N10 pilot justified the N12 continuation at the same limits.

| N=V | build seconds | ground-vector seconds | total solver seconds | peak RSS bytes | final CG relative residual |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 10 | 0.1617 | 0.1568 | 0.5972 | 109,035,520 | 7.29e−13 |
| 12 | 1.5830 | 1.2692 | 6.6917 | 625,856,512 | 7.37e−13 |
| 14 | 36.8127 | 48.5961 | 245.8755 | 9,033,125,888 | 8.51e−13 |

Slurm jobs 17797316 and 17797323 both completed with exit 0:0 and
eight-second allocation elapsed time. They ran on typhon-node11 with
Python 3.13.5, numpy 2.1.3, scipy 1.16.0, and one numerical-library
thread. The small raw results, accounting, manifests and uploaded
snapshots are preserved in the parent contribution's `results/` folder.
The source SHA-256 is
`ca27c231ea0d1fe0b92bff888158d1670f7901816dfe51f045f7466207b65fa2`
for all three runs and the audited source. No large vectors were fetched.

After these measurements, the coordinator requested a resource estimate
and prepared N14 continuation, to be considered only after publishing
the N10/N12 checkpoint. `estimate_n14.py` performs no many-body work;
it regenerates `n14_estimate.json` from the actual N12 timings. N14 has
20,058,300 states, 291,216,800 directed entries and a 3,574,834,804-byte
CSR. Scaling the measured peak by CSR size gives 10.73 GB. An intentionally
conservative simultaneous-storage estimate for H, a converted transpose,
a fully materialized subtraction capacity, contacts and separators is
14.76 GB, before allocator/workspace overhead. The requested **one CPU,
24 GB, ten minutes** leaves room for these temporaries. The simple work
scaling predicts about 121 seconds, with checkpoint and filesystem
variability still to be measured. Each response-vector checkpoint is
160,466,400 bytes and stays remotely outside `results/`.

After the N10/N12 checkpoint was published, the manager submitted the
unchanged solver using `n14.job.json` (Slurm job 17797368). The N14 allocation completed
with exit 0:0 in 249 seconds. Actual solver time was 245.88 seconds,
about 2.04 times the simple 120.57-second prediction, and actual peak
RSS was 9.03 GB, below both the 10.73-GB scaled estimate and the
24-GB allocation. The slower scaling is visible separately in basis
construction, the ground-vector product, and the two CG stages
(104.30 and 43.63 seconds). This measured outcome should replace the
simple timing model in any subsequent planning. No larger run is
requested. N14, like N12, is incompatible with period ten.

Two solves at relative tolerances 1e−9 and 1e−12 record actual residuals
and changes in every gamma. The second starts from the first solution.
The code rejects a failed solver status, a true residual beyond its
explicit tolerance budget, appreciable loss of reflection symmetry or
positivity, and disagreement with the q=0 fermion sum. These are floating
checks, not outward-rounded interval certificates.

There is also a conservative analytic finite-volume error diagnostic.
For even N=V, choose the principal material momentum |q|<=pi. The
unconstrained N-fermion sea on its q/L-shifted antiperiodic grid has energy
E_ch cos(q/L). All constrained Bethe states lie above this sea; any
nonzero sector therefore costs at least −E_ch[1−cos(2pi/(NL))]. At q=0,
the first unconstrained particle-hole costs 4sin(pi/L). Completeness of
the Bethe construction gives the full-bath lower bound

```
delta_N = min(4sin(pi/L), 4sin²(pi/(NL))/sin(pi/L)),  L=2N.
```

This bound decays as 2pi/N³ and is explicitly **not** a uniform bath gap.
The second expression is evaluated without subtracting nearby cosines.
If eta is the exact linear-solve residual and s=sqrt(alpha(1−alpha)),
then |error(T)|<=s eta/delta_N, |error(gamma(q))|<=N s eta/delta_N,
and |error(M)|<=4s eta/delta_N. The gap and norm argument were independently
checked by Team E's auditor. `summarize_response.py` evaluates these
inequalities from the fetched residuals. Because those residuals and
ground-state vectors are floating point, the resulting estimates remain
numerical diagnostics, with ground/energy rounding errors separately
reported; they are not interval certificates.

Metadata is written before matrix construction and again before CG.
The result records input/source SHA-256, versions, Slurm allocation ID,
node, thread settings, timings, memory, ground/contact checks, and both
response solves. A vector checkpoint is replaced atomically every 20
iterations and after each solve. SIGTERM/SIGINT requests save and stop at
the next callback. Checkpoints stay outside `results/`, on IAS. A restart
rebuilds the bath and accepts a checkpoint only when N, V, and solver
source hash match; it reruns the requested convergence stages.

## Reproduction

The manager alone submits cluster jobs. From the repository root:

```sh
python3 tools/typhon/typhon.py submit FRESH_RUN_NAME \
  contrib/unbounded_d10_numerics_20261128/compute/n10.job.json
```

The N12 recipe is analogous and followed the validated N10 pilot.
The N14 recipe was prepared from the measured N12 costs and submitted
only after the first published checkpoint. All recipes list the actual source/input files, direct small output to
`../results/response.json`, and place vectors in `../checkpoints`.
Use the driver's status, logs and fetch commands; completion requires
Slurm allocation state `COMPLETED`, exit `0:0`, and passing numerical
diagnostics. The driver preserves and hashes the uploaded source snapshot.

For a tiny local correctness check only, the same CLI accepts a JSON
input with N=V=4 or 6. `tiny_smoke.json` records N=V=2,4,6 and N=4,V=3;
the largest basis has 462 states. The local default Python lacked numpy;
these tiny checks used `/private/tmp/quartet-20261125-venv/bin/python`.
No sustained many-body computation was run on the Mac.

To regenerate the published summary, table and CSV from preserved results:

```sh
python3 contrib/unbounded_d10_numerics_20261128/compute/summarize_response.py \
  contrib/unbounded_d10_numerics_20261128/results/uc28-e-n10-20261128t2347/results/response.json \
  contrib/unbounded_d10_numerics_20261128/results/uc28-e-n12-20261128t2349/results/response.json \
  contrib/unbounded_d10_numerics_20261128/results/uc28-e-n14-20261129t0000/results/response.json \
  --prior contrib/markerless_thermodynamic_selector_20261118/checks.json \
  --output contrib/unbounded_d10_numerics_20261128/compute/response_summary.json \
  --markdown contrib/unbounded_d10_numerics_20261128/compute/response_table.md \
  --csv contrib/unbounded_d10_numerics_20261128/compute/finite_size_response.csv
```

The prior N4,6,8 rows are explicitly labeled 2026-11-18 saved results.
Their relative residuals are reconstructed from the reported absolute
residual and sqrt(alpha(1−alpha)); unavailable source-snapshot and
tolerance-comparison fields are left empty. N10, N12 and N14 are the new
IAS results. The N10 all-q vector agrees with the prior saved vector
within 2.33e−14. The new N12 ground residual is 7.66e−15, contact error
8.33e−16, canonical q=0 reference error 8.81e−15, and maximum change
when tightening CG tolerance is 3.49e−11. Its conservative residual
diagnostic bounds are recorded in `response_summary.json`.

For N14 the ground residual is 1.01e−14, maximum contact error
7.44e−15, canonical q=0 reference error 1.65e−14, and maximum change
when tightening CG tolerance is 1.42e−11. Source snapshots, successful
allocation exits, direct DFTs, positivity and CSR size formulas were
rechecked for all three fetched runs in `fetched_checks.json`.

The independent auditor compared the entire compact operator with a
separately constructed boson-coordinate operator in nine small (N,V)
cases, including N=V=4,6. Matrix and contact entries matched exactly
under the explicit basis permutation; ground vectors differed by at
most 2.6e−15 and response values by at most 3.3e−15. The independent
complete Bethe sums verify all momenta at N4 and N6. See the parent
`audit/` folder for the distinct implementation and recorded hashes.

## Scope of the finite-size outputs

The table should show gamma(0), gamma(2pi/N), its moving q value,
gamma(pi) at even N, local T_N, M_N, residuals, and tolerance differences.
`T_N+C/N`, C=0.0785757974922801, is labeled a hydrodynamic diagnostic;
it is not an extrapolation theorem or a bound.

The [finite-size table](response_table.md) and
[CSV with provenance](finite_size_response.csv) extend the local and
nonzero-q response data to N14. At N12,
T_N=0.0920060129432, M_N=0.192285638772,
gamma(2pi/N)=0.102689298422 and gamma(pi)=0.0938513883357.
Both the maximum response and the fixed-pi response rise from N10;
their changes have different meanings because q1 moves with N.
At N14, T_N=0.0930051516542, M_N=0.192394862592,
gamma(2pi/N)=0.102990156465 and gamma(pi)=0.0938862734541.

N12 and N14 are incompatible with the original period-10 background. Their q values
must not be interpolated and labeled exact period-10 harmonics. N10 is
compatible but cannot contain the actual 20-site balanced patch plus
unchanged exterior, so its free-bath response also is not a literal
thermodynamic selector comparison. A different scalable algorithm would
be required for compatible larger sizes such as N20. Finite response
saturation proves neither a uniform bound nor a microscopic CFT.

The possible next algorithm is described in
[DETERMINANT_ROUTE.md](DETERMINANT_ROUTE.md) and
[DETERMINANT_HEAT_CHECKS.md](DETERMINANT_HEAT_CHECKS.md): a roots-filtered
Cauchy–Binet representation of the exact contact heat kernel, with
independent tiny-case normalization, precision and sector-gap checks.
Naive float64 evaluation fails at long imaginary time, and no compatible
N20 susceptibility integral is claimed.
