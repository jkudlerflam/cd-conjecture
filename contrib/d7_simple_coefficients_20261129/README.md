# Simpler seven-state finite seeds

November 29, 2026. **Two physical data fields and two swaps on a single
complex line give six simple Fermi points at three flavours.** A second
seed removes both data fields. On compatible periodic rings the seven-letter
Hamiltonians admit exact nonzero-port selection of the four-site cell.
The Fermi-point certificates refer to a finite leading quadratic symbol.
The first finite-conversion calculation below quantifies the remaining
microscopic hierarchy. [Independent certificates](audit/README.md)

The on-site states are L0, L1, R0, R1, W, A, B. The bond contains six
unit head walks, the original sign on the A walk, conversion
`AR1 ↔ BR0` of amplitude $g$, and the port `WW ↔ BA−AB` of amplitude
$\lambda$. The projector on all three heads has coefficient $\nu$, with
an additional $\Delta$ on A and B. The fields act on L1 and R1, and
the two swaps are $|S1,S0\rangle\langle S0,S1|$ plus the conjugate,
$S=L,R$. Set the illegal-pair penalty to zero. Write $P=\lambda^2g^2$
and $\tau=w_0^2P$, where the neutral clock endpoint probability is
$w_0=1/4$ at two flavours and $(5-\sqrt5)/20$ at three.
[Literal bond and costs](physical/README.md)

### Three independently certified choices

| Choice | Physical parameters | Weak real spread | Weak modulus spread | Minimum $\lvert v\rvert/\tau$ | Minimum pair chord |
|---|---|---:|---:|---:|---:|
| Tied swaps, $n=3$ | $\nu=1,\ \Delta=4/27,\ U=P/24929$. Fields $(-47,84)U$, swaps $(-60,98)(1-i)U$ | $98/47=2.0851$ | $98\sqrt2/47=2.9488$ | $>2.86569\,10^{-5}$ | $>.04634713$ |
| Zero fields, $n=3$ | $\nu=1,\ \Delta=1/16,\ U=P/230$. Swaps $(1/1000+3i,-5i)U$ | $5000$ | $1.6667$ | $>1.52738\,10^{-4}$ | $>.05061181$ |
| Single swap, $n=2$ | $\nu=\Delta=1/2,\ U=P/216$. R1 field $U$ and LL swap $(1+i/8)U$ | $8$ | $\sqrt{65}/8$ | $>1.31625\,10^{-4}$ | $>.24179582$ |

The slope uses dimensionless cell momentum. Multiply the displayed
coefficient by $(n+1)\tau$ for the velocity in physical-site coordinates.
Pair chords use all $n(2n+1)$ unordered pairs, including doubles.
The tied $n=3$ result survives simultaneous changes of $\Delta$ by
$6.3\,10^{-9}$ in walk units and of each of the six physical weak
quadratures by $3.7\,10^{-8}\tau$. These independent changes include
breaking either tie. A six-quadrature variant at $\Delta=1/4$ gives
weak spread 1.64853. A second simple integer schedule at $\Delta=6/31$
has entries $(-12,19,-14,21,21,-34)P/16594$ and weak spread $34/12$.
[Exact data, slopes and perturbation boxes](audit/roots.json)

In the minimal-range basis the tied bond has 22 directed off-diagonal
matrix units and five one-site projectors, or 13 real Hermitian off-diagonal
quadratures and five diagonal terms. Fixing the swap direction leaves four
independent weak amplitudes. The prescribed schedule ties these to one
scale $U$, itself fixed by $g,\lambda$. It has two continuously variable
physical inputs after fixing walk units and the stated $\nu,\Delta,K$.
With a free common weak strength there would be a third input. At
$g=1/32,\lambda=1/128$ the full minimal-range coefficient spread is
$1.0217\,10^{10}$ in either real or complex units. Embedding the one-site
projectors symmetrically in the 49-by-49 bond gives 67 nonzero matrix units
and full spread $2.5957\,10^{10}$ in the L0-reference convention.
The five-projector form removes constants and telescoping differences.
The field-free choice has 22 directed units and three projectors.
[All conventions, basis changes and complete ratios](physical/bond_costs.json)

At the same dyadic witness the per-wrong-cell selection margins exceed
0.01839458 for the listed four-site members and 0.07882033 for the
three-site member. The sufficient conditions are $\Delta>|g|$,
$\epsilon<\gamma_\nu$ and
$\sigma_\nu(1-\epsilon/\gamma_\nu)>2\sqrt2|\lambda|$,
with $\epsilon=\max_S|u_S|+\max_S|\kappa_S|$. The comparison
minimizes over charges on rings of length a multiple of the chosen cell.
[Nonzero-port selector](../d7_campaign_20261129/NONZERO_PORT.md)

### Finite conversion changes the crossings

We retained the full conversion $g$ in the active two-cell resolvent at
order $\lambda^2$. The table counts crossings of its quadratic part. The
last column divides the operator norm of the remaining, nonquadratic
two-cell term by the smallest leading cell-momentum slope, in the same
energy units. The ratio is a local comparison.

| Seed | $g=1/32$ | $1/128$ | $1/512$ | $1/2048$ | Local interaction / slow slope at $1/2048$ |
|---|---:|---:|---:|---:|---:|
| Single swap, $n=2$ | 4 | 4 | 4 | 4 | 0.000148 |
| Zero fields, $n=3$ | 0 | 0 | 2 | 6 | 0.9436 |
| Tied, $\Delta=4/27$ | 0 | 4 | 6 | 6 | 0.07076 |
| Small integers, $\Delta=6/31$ | 0 | 6 | 6 | 6 | 0.01665 |
| Balanced, $\Delta=1/4$ | 0 | 6 | 6 | 6 | 0.01507 |

All twenty finite-conversion counts in the table now have **rigorous
certificates**. A separately assembled physical-word solve bounds its
error by a positive quadratic form in the residual. Rational sign,
derivative and eigenvalue-gap tests then control the true Bloch
determinant. In particular, the tied member has six simple roots at
$g=1/512$, pair chord $>.04168401$, and a numerical minimum slope
$1.69494\,10^{-5}\tau$. It retains six and a pair chord $>.014$
when $\Delta$, $g$ and every physical weak quadrature vary simultaneously
by $7.0\,10^{-13}$, $1.4\,10^{-11}$ and $3.4\,10^{-9}\tau_0$,
respectively. All four three-flavour members have a certified absence of
quadratic crossings at $g=1/32$, where the nonzero-port selector still
has a positive margin. [Exact finite certificates](audit/finite_certificates.json)
and [physical perturbation bounds](constraints/CONTINUATION.md)

At fixed $\lambda=1/128$, changing
$g$ from $1/32$ to $1/512$ multiplies the tied full coefficient ratio
by 256, to $2.616\,10^{12}$. The first grid point with six tied crossings still has a local
nonquadratic/slow-slope ratio of 1.1323. Independent signed-word Schur
complements reproduce all 20 crossing counts. This calculation concerns
the coefficient of $\lambda^2$ in the selected sector. The many-body
thermodynamic matching, interacting infrared theory and an unbounded
sequence at fixed $d$ remain open. [IAS data](data/finite_conversion.json)
and [independent finite-conversion audit](audit/finite_check.json)

For a direct simplicity comparison, evaluate each three-flavour point at
the **largest tested conversion with six certified quadratic crossings**,
fixing $\lambda=1/128$. The full weak-to-walk hierarchy depends on this
choice. The table uses the minimal-range physical basis described above.

| Member | $g$ | Full real spread | Full complex-modulus spread | Local interaction / leading slow slope |
|---|---:|---:|---:|---:|
| Small integers, $\Delta=6/31$ | $1/128$ | $4.430\,10^{11}$ | $4.430\,10^{11}$ | 4.266 |
| Balanced, $\Delta=1/4$ | $1/128$ | $4.658\,10^{11}$ | $4.658\,10^{11}$ | 3.859 |
| Tied swaps, $\Delta=4/27$ | $1/512$ | $2.616\,10^{12}$ | $2.616\,10^{12}$ | 1.132 |
| Zero fields, $\Delta=1/16$ | $1/2048$ | $1.679\,10^{16}$ | $5.598\,10^{12}$ | 0.944 |

The two field-free swaps also illustrate a constraint on simplicity.
With both fields zero at $\Delta=1/16$, if solely the LL swap has a
nonzero real part, any six-root point requires real-quadrature spread
above 325 in the original real-walk basis. If the sole real part is on
RR, the bound is 225. This holds for arbitrary magnitudes of both
imaginary swaps. [Independent exact coefficient proof](audit/sparse_necessary.json)

### Transfer to four flavours

For eight unit roots the first two normalized determinant coefficients
must obey $|a_7|\le8$, $|a_6|\le28$. The field-free three-flavour
ratio $\Im\kappa_L:\Im\kappa_R=3:-5$ at $\Delta=1/16$ forces
$\Re a_6>2184.9$ once the first inequality is imposed, even with
arbitrary real LL and an independently variable imaginary scale.
The tied, small-integer and balanced schedules also fail at four
flavours when their real and imaginary scales can vary independently
at their respective masses. Their lower bounds are 3881, 5670 and
9033. Other four-flavour controls can have eight crossings.
[Proof and reproducible exclusions](constraints/README.md)

The [interface](INTERFACE.md) has parameters for other teams. The
[claim ledger](CLAIMS.md), [audit](audit/README.md), [IAS records](RUNS.md)
and [progress ledger](PROGRESS.md) record assumptions, checks and provenance.
