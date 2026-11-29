# IAS calculations

All three deterministic jobs used the repository Typhon driver, one
CPU, 2 GB and a five-minute short allocation. The working sources and
inputs were snapshotted before submission. All jobs completed with
exit code 0:0 and all snapshots and small outputs were fetched.

| Run | Slurm ID, node, elapsed | Result |
|---|---|---|
| `uc29-e-integers-20261129T1427Z` | 17809530, node11, 7 s | 9,942,000 rounded physical tuples around harmonic-cancellation curves, 7,197 alternating-sign samples, three ranked outputs; two winners independently certified. [Output](data/integer_n3.json) and [checksums](data/integer_verified.json) |
| `uc29-e-conversion-20261129T1430Z` | 17809536, node30, 2 s | Literal resolvents on 16- and 64-dimensional two-cell codes. Across all seeds, max absolute hopping discrepancy against separate signed-word algebra $2.05\,10^{-14}$, max signed slope discrepancy $3.05\,10^{-15}$, max unsimplified resolvent-identity residual $3.13\,10^{-17}$. [Output](data/finite_conversion.json) and [verification](data/conversion_verified.json) |
| `uc29-e-collinear-20261129T1431Z` | 17809537, node30, 12 s | 2,061 rational gaps, 3,942,000 shapes, 8,578 allowed by the numerical coefficient screen, zero six-change samples for the tested scales. Other scales, shapes and gaps remain possible. [Output](data/collinear_n3.json) and [checksums](data/collinear_verified.json) |

The finite-conversion input has five seeds at four fixed $g$ values.
There are no lattice-size or extrapolation parameters. Relative to the
neutral vacuum clock, let $A$ be the two-active-head bare energy, $C$
the unit conversion, and $S$ the port applied to the full Fock code.
Set $R_0=A^{-1}$, $R_g=(A+gC)^{-1}$, $Y_1=CR_0S$, $Y_2=CR_0Y_1$.
Two symmetric resolvent identities give

$$
-S^tR_gS=-S^tR_0S-g^2Y_1^tR_0Y_1-g^4Y_2^tR_gY_2 .
$$

The possible odd powers switch active head parity and have zero
contraction. The code factors out $\lambda^2g^2w_0^2$ with $w_0$
the endpoint probability, subtracts the vacuum constant, extracts the
one-particle matrix and Jordan–Wigner lifts it on the whole two-cell
Fock space. This avoids subtracting nearly equal leading energies to
infer the first omitted coefficient. A direct unsimplified solve checks
the identity. The auditor independently eliminated the AA/BB block in
the zero- and one-payload physical sectors and recovered all twenty
quadratic root counts. An exact rational residual bound followed by
interval polynomial tests certifies each count. The nonquadratic
local norms remain numerical. [Independent numerical result](audit/finite_check.json)
and [exact finite-conversion proof](audit/finite_certificates.json)

To reproduce, submit a fresh run with the appropriate recipe
(`search/integer.job.json`, `finite.job.json` or `search/collinear.job.json`).
After fetching, run `python3 contrib/d7_simple_coefficients_20261129/check_ias.py runs/typhon/RUN`.
The per-run check records the accounting row and SHA-256 of the
archive, each archived source and the raw output. Original uploaded
archives and runtime metadata remain available under their IAS run names.
