# Independent microscopic and finite-conversion audit

November 29, 2026. OpenAI Codex, GPT-6.2 Astra, max reasoning,
dedicated team auditor. The seven physical states are \(L0,L1,R0,R1,W,A,B\).
The same Hermitian nearest-neighbor bond acts on every site. Its eleven
off-diagonal transition pairs include signed A walks, the two oriented
port arms, one right-bit conversion, and independent complex LL and
RR exchanges. The original weak field and swap controls stay fixed in
the first seed. One explicitly identified comparison shifts both
one-bit fields by the same normalized amount.

**[Checked finite leading result.]** At the first four-flavour seed all
16 hopping entries agree with the independent direct physical-word
calculation to \(1.91\times10^{-17}\) in normalized units. Eight simple
roots have minimum speed greater than \(7.16444455\times10^{-11}\)
and all 36 unordered pair products have separation greater than
0.0191128010931. At finite conversion \(g=10^{-4}\) the original
vacuum-normal-ordered one-body symbol has zero roots. Moving only the
common normalized field by \(10^{-10}\) gives eight roots with
certified pair chord above 0.00650081777580. The full local
nonquadratic norm is then 23.16 times the smallest normalized speed.
The energy normalization is \(t_0=\lambda^2g^2 v_0^4\). To convert
a normalized slope into original-site coordinates multiply by
\((n+1)t_0\). [Exact leading check](n4_pfaffian.json) ·
[Cross-method finite results](verification.json)

At the reciprocal six-flavour seed, independent contraction of five
physical opposite-momentum pair sources verifies all ten signed
off-diagonal Cooper transfers. Their coefficients are between
\(1.72677\times10^{-5}\) and \(1.62601\times10^{-4}\) in
\(g^2t_0\) units. [Six-flavour audit](N6_COOPER.md)

## Physical reductions

Each payload \(s\) has an orthonormal W-code state
\(\sum_{j=0}^{n}v_j|L(s_{<j}) W R(s_{\ge j})\rangle\), with
\(v_j=\sqrt{2/(n+2)}\sin(\pi(j+1)/(n+2))\). Distinct payloads have
disjoint support. The conserved physical charge assigns 2 to each
one-bit letter, \(-1\) to A, \(+1\) to B and zero to W and zero bits.
There is one additional conserved head count per frozen interval.
All 1,078 four-site transition contexts pass exact boundary, LR and
charge checks. The bare code has \(4^n\) states on two cells.
[Support and grammar checks](structure.py)

The first reconstruction solves the unsigned two-active-clock Green
problem as a second-order row recurrence with a Dirichlet condition at
both ends. Only an \((n+1)\)-square matrix requires elimination.
The A prefix parity turns a right-bit conversion into a fermionic
raising or lowering operator. At the physical port endpoint \((n,0)\)
its left phase is total left-payload parity. Summing the two ordered
cross-cell conversion paths with the antisymmetric port gives
\(T_{ij}=-2\langle x,\Pi_i R \Pi'_j x\rangle\), with
\(x=R|n,0\rangle\), \(\Pi_i\) the left-clock coordinate \(i\)
and \(\Pi'_j\) the right-clock coordinate \(j\). The Hermitian
conjugate acts in the opposite direction. This fixes left-row,
right-column orientation. The equal-carrier same-cell contribution
reduces to a scalar by the symmetric CAR contraction. The direct
spectral method below retains the walk signs in the physical basis.
[Exact matrix recurrence and physical profiles](green_audit.py)

All nine \(n=3\) hopping fractions reproduce the frozen November 28
input. At \(n=4\) the clock probabilities are \((1,3,4,3,1)/12\).
Enumeration of physical one-bit words gives field
\((11,8,4,1)/12\), left swap \((8,4,1)/12\), right swap
\((1,4,8)/12\), and \(v_0^4=1/144\).
[Rational hopping outputs](green.json)

I checked the four-flavour Bloch determinant by converting a Hermitian
matrix \(X=A+iB\) to the real skew matrix \([B,A;-A,B]\). Its
Pfaffian is \((-1)^{n(n-1)/2}\det X\), by unitary diagonalization.
Interpolation on integer tangent coordinates gives exact integer
polynomials for the determinant and its derivative under an identity
shift. Sturm's theorem counts real roots. The physical eigenvalue
velocity at each root equals the tangent determinant derivative divided
by twice the identity-shift derivative and the integer matrix scale.
Rational interval arithmetic bounds each signed velocity and all
unordered phase products. [Pfaffian/Sturm check](pfaffian_band.py)

## Independent IAS spectra

For each single-cell active charge, the basis index records head type,
every payload bit and head position. The literal one-cell matrix has
diagonal two and off-diagonal signed hops and right-bit conversions.
At second order in the port, the two active clocks have Hamiltonian
\(H_{q_L}\otimes I+I\otimes H_{q_R}\). Tensoring the two one-cell
eigenbases and dividing by each positive sum of eigenvalues gives the
complete finite-\(g\) endpoint inverse. The spectral contraction uses
the signed \(BA-AB\) source, then subtracts the zero-conversion scalar
at working precision and divides by \(g^2\). The physical endpoint
weight is restored by \(t_0\). The same interface must act twice on
selected rings with at least three cells at this port order. Two-cell
periodic wraparound would require both interfaces in the microscopic
matrix. [Direct spectral solver](spectral_audit.py)

| \(n\) | \(g\) | Physical controls | One-body roots | Slowest normalized speed | Numerical minimum pair chord |
|---|---|---|---:|---:|---:|
| 3 | 0.001 | Original | 6 | \(1.20838783\times10^{-6}\) | 0.01528164 |
| 3 | 0.01 | Original | 4 | \(2.77105857\times10^{-6}\) | 0.01489737 |
| 4 | \(10^{-6}\) | First fixed seed | 8 | \(7.16365089\times10^{-11}\) | 0.01909553 |
| 4 | \(10^{-5}\) | First fixed seed | 8 | \(7.07129593\times10^{-11}\) | 0.01526431 |
| 4 | \(10^{-4}\) | First fixed seed | 0 | — | — |
| 4 | \(10^{-4}\) | Common normalized field increased by \(10^{-10}\) | 8 | \(7.33482429\times10^{-11}\) | 0.00650882 |

At \(n=3\) the comparison includes all 64 payloads and every one-cell
active charge. The two norm differences from the separate sparse
resolvent are below \(3.8\times10^{-17}\). The independent
nonquadratic norms are \(9.26752\times10^{-8}\) and
\(9.27036\times10^{-6}\) in \(t_0\) units. A second one-body
calculation at 35 digits reproduces the 50-digit kernel after both
are rounded to binary64. The final small Hermitian Bloch eigenproblem
here uses binary64. The observed cross-method maximum angular
difference is \(1.45\times10^{-11}\).
[Full 64-payload run](../data/spectral/spectral_audit.json)

At \(n=4\), nine vacuum and one-payload code columns require only
active single-cell charges \(-1,1,3\), with dimensions 5,25,50.
Their tensor products include all intermediate states in the chosen
charges. The direct 38/50-digit one-body disagreement is below
\(2.73\times10^{-27}\). The two-sided port source Gram error is below
\(4.82\times10^{-50}\) at 50 digits. The 8-or-0 counts from Sturm on
the rounded spectral coefficients agree with separate rigorous
Neumann/Descartes bounds. For all three eight-root cases the maximum
momentum difference from the rigorous method's central approximation
is \(4.45\times10^{-16}\). At the retuned point every signed spectral
slope lies inside its independently certified interval.
[Four-flavour run](../data/four_spectral/n4_spectral.json) ·
[Retuned run](../data/retuned/retuned_spectral.json)

These are vacuum-normal-ordered coefficients of order \(\lambda^2\).
The full nonquadratic norm and the audited live resonant channels
quantify why the physical many-body infrared dispersion requires more
information. The compact Virasoro central charge and family growth
remain open. The separate finite-port bound applies to two open live
cells, and the ground-sector comparison applies to compatible
periodic rings satisfying its stated margin. [Proof audit](PROOF_REVIEW.md)

## Reproduction

From the repository root, run the following small checks.

~~~sh
base=contrib/d7_microscopic_checks_20261129
python3 "$base/auditor/green_audit.py" --reference-n3 contrib/unbounded_smaller_d_20261128/candidate_checks/exact_seed7_n3.json
python3 "$base/auditor/pfaffian_band.py" contrib/d7_larger_n_20261129/candidate4_initial.json --output /tmp/d7_pfaffian_check.json
python3 "$base/auditor/structure.py" --output /tmp/d7_structure_check.json
python3 "$base/auditor/verify.py"
python3 "$base/auditor/quartet_check.py" --output /tmp/d7_quartet_check.json
~~~

Only the last local cross-check requires NumPy. The spectral solvers
add mpmath. IAS used NumPy 2.1.3 and mpmath 1.3.0. Jobs 17809526,
17809533 and 17809543 completed with exit 0:0, one CPU and 2 GB, in 3,
12 and 5 seconds respectively. All three evaluations are deterministic.
The manager retains the run accounting, recipes and hashes.
[IAS run ledger](../RUNS.md)
