# Independent audit of the seven-bit five-mode members

December 7, 2026. **[Checked by interval proof.]** The shortened input,
the two coordinated-phase inputs and the input with a single RR phase each
have ten simple Fermi points and 55 distinct momentum sums in the original
seven-state leading symbol. Each crossing has four negative eigenvalues,
one zero and two positive eigenvalues. Five move in each direction. The
table gives strict lower bounds. Speed is measured in units of
$\tau=\lambda^2g^2w_0^2$ per unit of eight-site cell momentum.

| Input | Minimum absolute speed | Pointwise pair-product chord | Independent mass halfwidth | Each of six weak halfwidths | Pair-product chord throughout the box |
|---|---:|---:|---:|---:|---:|
| [Original](original_point.json) | $2.74294\,10^{-10}$ | .00501150 | $3\,10^{-12}$ | $3\,10^{-14}$ | [.00101150](original_box.json) |
| [Shorter real controls](short_point.json) | $2.8027594\,10^{-10}$ | .00610755 | $5\,10^{-12}$ | $10^{-13}$ | [.00074704](short_box.json) |
| [Two tied phases](tied_point.json) | $8.7340304\,10^{-11}$ | .00993591 | $3\,10^{-12}$ | $10^{-13}$ | [.00075602](tied_box.json) |
| [Single RR phase](single_point.json) | $6.2830558\,10^{-11}$ | .00446898 | $2\,10^{-12}$ | $3\,10^{-14}$ | [.00035899](single_box.json) |
| [Largest phase amplitudes](strongest_point.json) | $1.64715717\,10^{-11}$ | .00201052 | $3\,10^{-14}$ | $10^{-15}$ | [.00041051](strongest_box.json) |

All six weak real coordinates may vary independently at the same time
as the mass. The bound holds with the two field coordinates taken as
$(\mu,\eta)$ or as the two literal fields $(u_L,u_R)$.
It allows both imaginary exchanges to vary independently around a tied
or one-phase center. The original member's prior sufficient mass
halfwidth was $10^{-20}$ with weak halfwidths $3\,10^{-14}$.
The spectrum and velocities here use the unbiased W clock, the equal
real carrier walks, the signed conversion and the antisymmetric port at
the order $\lambda^2 g^2$. An interacting Virasoro limit of these
fixed Hamiltonians remains open. [Original certificate and assumptions](../../d7_seven_bit_retuning_20261203/README.md)

## Physical reconstruction and velocities

At $n=7$, put $R=(2aI-\operatorname{Adj}(P_8\square P_8))^{-1}$
and $x=Re_{(7,0)}$. The two antisymmetric port channels give
$T_{ij}=-2\langle P_i^{\rm row}x,R P_j^{\rm col}x\rangle$.
The two same-cell terms give a scalar by the fermionic anticommutator.
In this audit, a rational recurrence across square-grid rows enforces
both Dirichlet endpoints and checks the original grid equations. Its
49 entries agree exactly with a separate path-polynomial moment
recurrence, including the reversed first index, the minus sign and
the factor of two. [Signed conversion derivation and row solver](../../d7_larger_n_20261129/audit/README.md) · [Independent moment recurrence](../../d7_all_n_20261129/path_transfer.py)

The W probabilities are enclosed through the cubic for
$2\cos(2\pi/9)$. Acting with L1 and the two directed exchanges on
literal one-particle clock words gives the diagonal left-field profile
$p_i=\sum_{j>i}w_j$ and upper-diagonal LL and RR profiles
$\sum_{j>i+1}w_j$ and $\sum_{j\le i}w_j$.
The onsite matrix is $M$. The cell Bloch convention is
$H(z)=M+zT+z^{-1}T^t$. The resulting upper matrix entry uses the
coefficient of $|L1,L0\rangle\langle L0,L1|$ or its R counterpart.

For each real momentum arc, bisection isolates its root to Cayley
width $2^{-110}$. Write $C$ for a nonsingular six-orbital principal
submatrix of $H$ and $b$ for its column to the omitted orbital. At
the zero the vector $v=(1,-C^{-1}b)$ is a physical null eigenvector
in that orbital order. We enclose the normalized Hellmann–Feynman
velocity directly,

$$
 {v^*i(zT-\bar z T^t)v\over v^*v}.
$$

Symmetric elimination on $C$ gives the six nonzero inertia signs.
The proof encloses each of the 1,485 distances between the products
$z_i z_j$, $i\le j$. The full-circle root count below includes
possible roots at either Cayley chart endpoint.
The separate standard-library rational checker was also rerun on all
five points. Its tangent and cotangent charts use monotone rational
intervals and the slope formula $P'/(2\operatorname{tr}\operatorname{adj}D)$.
[Physical-vector checker](point.py) · [Rational two-chart checker](../../d7_seven_bit_retuning_20261203/witnesses/rational_check.py)

## A mass and weak-coupling box

**[Proved at each displayed box.]** For $A(z)=T^t+zM+z^2T$ the
degree-14 polynomial $P(z)=\det A(z)$ is self-inversive. On
$|z|=10^{-3}$, its quadratic monomial dominates the other fourteen
monomials throughout each box. Rouché's theorem therefore gives two
zeros inside this disk counted with multiplicity. The nonsingularity
of $T$ gives two exterior reciprocal-conjugate zeros, leaving a
maximum unit-circle multiplicity of ten. Ten disjoint circular arcs
with opposite endpoint determinant signs then give exactly one simple
zero apiece. Each root varies continuously in its own arc over the
connected box. A second zero eigenvalue would give a multiple
determinant zero, so the fifth-band index and the sign of each velocity
are also constant throughout the box.
[Checker](stability.py)

To bound the mass dependence, every entry of $R$ is positive above
the carrier threshold, with $R'=-2R^2$ and $R''=8R^3$. The product
rule applied to three resolvent entries in each term of $-T_{ij}$
gives $T'_{ij}\ge0$ and $T''_{ij}\le0$. At mass halfwidth $r$,
the exact secants on $[a_0-2r,a_0-r]$ and $[a_0+r,a_0+2r]$
bound every $T'_{ij}$ throughout the box. Write their entrywise
midpoint as $D$, and the Frobenius norm of the half-difference as
$K$. With $\delta=a-a_0$ this gives
$T(a)=T_0+\delta D+E_T$ with $\|E_T\|\le |\delta| K$.
We keep the same scalar $\delta$ on all entries of $D$.

At the 15 equispaced phases on the small circle, interval arithmetic
encloses the center determinant and $\|A_0^{-1}\delta A\|\le\xi$.
The directional mass contribution is bounded through
$\|A_0^{-1}(D^t+z^2D)\|r$. The remaining mass contribution is at
most $\|A_0^{-1}\|(1+|z|^2)Kr$. The six weak errors contribute
$\|A_0^{-1}\|\,|z|\sum_i\|B_i\|e$, with generators $B_i$ and
weak halfwidth $e$. Thus $|\delta\det A|\le |\det A_0|[(1+\xi)^7-1]$.
The degree-14 discrete Fourier inversion bounds each scaled
coefficient error by the mean of the fifteen determinant errors.
The Rouché test subtracts the sum of all fifteen coefficient errors
from the center's monomial dominance margin. The checker separately
verifies $\|T_0^{-1}(T-T_0)\|<1$.

On the physical circle take the same principal block $C$ and vector
$v$ at an arc endpoint. The scalar Schur complement is $s=v^*H_0v$.
Let $E=H-H_0$ and let $Q$ include the six chosen orbitals. Completing
the square gives

$$
 s_{\rm new}=s+v^*Ev-
 (Q^*Ev)^*(C+Q^*EQ)^{-1}(Q^*Ev).
$$

Write $g=1/\|C^{-1}\|_F$. When $g>\|E\|$ the final term has
absolute value bounded by $\|Ev\|^2/(g-\|E\|)$. For the linear
mass variation in the first term the audit evaluates
$|v^*(zD+\bar zD^t)v|r$, then adds $2Kr\|v\|^2$ for the
remainder. Each independent weak generator contributes
$|v^*B_i v|e$. Analogous bounds on $\|Ev\|$ retain the
directional action on $v$. These bounds prove that the sign of $s$
and the inertia of $C$ survive at all twenty guard endpoints.
The full mass-derivative norm is large near the threshold. Its
Rayleigh coefficient in the guard vectors has absolute value below
0.052 throughout the list of nominal guard endpoints.

For $(\mu,\eta)$ the field generators are $I,P=\mathrm{diag}(p_i)$.
For $(u_R,u_L)$ they are $I-P,P$. Since $0\le P\le I$, replacing
$I$ with $I-P$ can only reduce each field-generator bound on
$|v^*B_i v|$, $\|B_i v\|$ and $\|B_i\|_F$. Each proof therefore
covers either of these independent two-field boxes. Rational centers
and arc rotations are recorded in each JSON. If
$s_i=\tan(h_i/2)$, a point on the $i$th arc of angular halfwidth
$h_i$ has chord distance at most $2s_i$ from its center. Radii for
product arcs add, including doubled momenta.

## Literal coefficients and sector selection

For each point the report counts the six signed walks,
two opposite port transitions, one conversion and two swaps.
All five have eleven Hermitian transition supports, twenty-two
directed off-diagonal matrix units and five nonzero on-site
projectors. In the one-site projector basis plus real Hermitian
transition quadratures, the one-phase points use 17 real terms and
the two-phase points use 18. In a symmetric split over all 49 bond
diagonals there are 45 nonzero diagonal matrix units, hence 67
nonzero bond matrix units. The zero of energy is $E_{L0}=E_{R0}=0$,
the walk magnitude is one and there are no telescoping differences.
The tied and single-phase schedules each have five independent weak
real controls before their values are fixed. A uniform diagonal
on-site rephasing multiplies the two factors of every same-side swap
by opposite phases, leaving its coefficient invariant.

The two checks use $K=0$, $\nu=5/3$ and
$\Delta=1.88619-2\cos(\pi/9)$, which exceeds $g$ in both cases.
At $g=\lambda=10^{-6}$ the sector margin exceeds .00385920
per wrong cell on rings of length divisible by eight. At
$g=1/200$, $\lambda=1/1000$ it exceeds .00103360, with
$\tau\simeq1.68936\,10^{-14}$. At the latter witness the tied
point has full real-coefficient spread about $9.90596\,10^{21}$,
and the single-phase point has about $1.23825\,10^{22}$. Both
full complex-magnitude spreads are about $3.60356\,10^{15}$.
For $(\operatorname{Im}\kappa_L,\operatorname{Im}\kappa_R)=
(15,-80)10^{-9}$, the weak real spread is 21,000,929.01 and the
full real spread at the same selector is about $6.60397\,10^{21}$.
The inputs for both selector witnesses, their weak-only spreads,
and both basis counts are reported in the corresponding point JSON.
The selector compares microscopic ground energies across cell
patterns. It supplies no quantitative control of higher-order
dressed-band corrections at these fixed couplings. [Finite-ring sector comparison](../../d7_campaign_20261129/NONZERO_PORT.md)

## Independent exclusion checks

**[Checked.]** At $a=1.88619$, set $\kappa_R=0$ and let
$(u_L,u_R,\operatorname{Re}\kappa_L)$ vary independently by
.001 around $(.0553056127,-.3150136966,.02748936598)$.
There are at most eight unit roots counting multiplicity for every
$\operatorname{Im}\kappa_L\in\mathbb R$. For the normalized
Bloch coefficients $A_j=F_{7-j}/F_7$, ten unit roots require
$|A_3|\le 10|A_2|+146|A_1|+1130$. Indeed the remaining four roots
form a self-inversive quartic with $|r_4|=1$ and $|r_3|=|r_1|$.
Removing the ten-unit factor bounds $|r_1|\le|A_1|+10$ and
$|r_2|\le |A_2|+10|A_1|+55$, with 55 the number of degree-two
complete homogeneous monomials in ten variables. Expanding the
product at degree three gives the inequality. Direct trace formulas
for $\det(I+sT^{-1}M+s^2 T^{-1}T^t)$ supply $A_1,A_2,A_3$
as centered polynomials in the four varying controls. Conjugation
reduces the unrestricted imaginary part to the half-line. The
compactification $t=x/(1-x)$, $0\le x\le1$, covers it in 21
verified intervals. The ratio of the necessary ceiling to $|A_3|$
is less than .011401. The underlying degree stays fourteen and
off-circle roots occur in pairs. [Trace proof and data](deleted_rr.json) · [Checker](deleted_rr.py)

**[Independently reconstructed coefficients and replayed covers.]**
At the four exact original real controls, ten unit roots require
$|\operatorname{Im}\kappa_L|<4.96\,10^{-9}$ and
$|\operatorname{Im}\kappa_R|<2.75\,10^{-8}$. The separate
single-phase ceilings are $.894\,10^{-9}$ for LL and $4.19\,10^{-9}$
for RR. We expanded the Laurent determinant directly in both phase
variables with a signed permutation-subset recurrence, starting
from the rational physical transfer. This replaces the researcher's
two-phase interpolation. The resulting intervals pass the same
three global phase charts and five refined strips and axes. In the
Bernstein root-count step, an unknown sign is allowed to take either
value. Leading and trailing strings of $m$ and $l$ zero coefficients
allow alternating sign choices that add $m+l$ variations to the
interior bound, thereby covering both endpoint multiplicities.
Adding two adjacent closed-interval bounds can count a shared endpoint
twice and gives a valid upper bound. The all-real point has reciprocal
crossings and repeated zero momentum sums.
[Independent coefficients and replay](phase_check.json) · [Global phase checker](../phases/phase_bound.py)

**[Checked uniform weak-spread lower bound.]** At fixed
$a=1.88619$, all four original literal real coefficients
$(u_L,u_R,\operatorname{Re}\kappa_L,\operatorname{Re}\kappa_R)$
can vary independently by $.0002$ around the original tuple.
Ten physical crossings with 55 distinct unordered momentum sums
then require an original nonzero real-quadrature spread of at least
$242164.382$. We expanded the six-variable determinant directly
in four centered real displacements and two unrestricted phases.
Feeding these interval coefficients to the manager's compactified
Vieta test reproduces its three chart leaf counts of 37, 193 and
706, and its two single-phase axis counts of two and four.
At all sixteen real corners and two phase pairs per corner,
independent angular determinant evaluations also reproduce all eight
of the manager's Laurent coefficients, giving 256 comparisons.
The maximum enclosed absolute discrepancy is below $1.52\,10^{-81}$.
[Independent centered expansion and corner checks](shape_check.json) · [Manager's coefficient bounds](../quantized/shape_bound.json)

With both phases nonzero the first absolute imaginary quadrature is
at most $1.3\,10^{-6}$. With a single phase, its bound is
$2.5\,10^{-7}$ for LL and $1.3\,10^{-6}$ for RR. If both phases
vanish, complex conjugation gives opposite momenta and repeated
zero sums. Even a ten-point subset of fourteen reciprocal points
contains at least two full reciprocal pairs, allowing for the fixed
points $z=\pm1$. Thus nonresonance supplies a nonzero component at
most $1.3\,10^{-6}$, while the R1 field magnitude is at least
.3148136966. Dividing proves the quoted original-basis bound over
this box. The phase ceilings themselves only assume ten unit roots,
counted with multiplicity.

## Reproduction and provenance

The independent auditor was `/root/seven_audit` (OpenAI
GPT-6.2 Astra, max reasoning). The manager and the two researchers
supplied their input tuples. The physical-vector, Schur/Rouché
and trace checks here were derived separately from the main
grid/Cayley verifier. The rational path and clock routines and
literal word enumeration are reused from the linked previous audits.
These calculations used Python 3.12, NumPy and python-flint 0.9.
The point and box checks take under one second per input on the local
workstation. The full fixed-background phase replay takes roughly
20 seconds. No cluster computation was required for the audit.

From this contribution's root, run

```sh
python audit/point.py tied_input.json
python audit/point.py single_phase_input.json
python audit/point.py strongest_input.json
python audit/point.py short_input.json
python audit/point.py ../d7_seven_bit_retuning_20261203/witnesses/five_modes.json
python audit/stability.py tied_input.json --mass-radius 3e-12 --weak-radius 1e-13
python audit/stability.py single_phase_input.json --mass-radius 2e-12 --weak-radius 3e-14
python audit/stability.py strongest_input.json --mass-radius 3e-14 --weak-radius 1e-15 --shift .0002
python audit/stability.py short_input.json --mass-radius 5e-12 --weak-radius 1e-13 --shift .0005 .00035 .00035 .0007 .0011 .00095 .0007 .0004 .0003 .00055
python audit/stability.py ../d7_seven_bit_retuning_20261203/witnesses/five_modes.json --mass-radius 3e-12 --weak-radius 3e-14 --shift .0005
python audit/deleted_rr.py
python audit/phase_check.py
python audit/shape_check.py
python ../d7_seven_bit_retuning_20261203/witnesses/rational_check.py tied_input.json
```
