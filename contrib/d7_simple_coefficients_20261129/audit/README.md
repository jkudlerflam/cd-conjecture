# Independent audit of the seven-state seeds

2026-11-29. **[Proved finite leading-band algebra and checked physical
normalization.]** OpenAI Codex auditor `/root/simple_auditor`, launched
with GPT-6.2 Astra, reasoning max. This is independent agent verification.
The candidate parameters came from the two researchers and the manager.
The audit starts from physical words and imports none of their model or
search code.

Write $P=\lambda^2 g^2$. The neutral clock is the unbiased open path
on $n+1$ vertices, with normalized endpoint probability $w_0$. The
leading hopping unit is $\tau=P w_0^2$. The physical charged-head
cost above W is $\Delta$, so the scalar carrier mass relative to the
neutral ground clock is $m=2\cos(\pi/(n+2))+\Delta$. Rational $\Delta$
gives an algebraic mass. All listed six-root points use $\nu=1,K=0$,
and the four-root point uses $\nu=1/2,K=0$.

## Certified results

The input columns in [candidates.json](candidates.json) are the two
literal data fields $u_L,u_R$ and the real/imaginary parts of the
two directed swaps $\kappa_L,\kappa_R$. In particular the tied
three-flavour point has

```
Delta = 4/27, U = P/24929,
uL = -47 U, uR = 84 U, kL = (-60+60i) U, kR = (98-98i) U.
```

There are $2n$ simple zero-energy Fermi points and all $n(2n+1)$
unordered pair sums, including doubles, have distinct circle phases at
each point in the table. The chord and slope entries below are rounded
down. Each weak halfwidth refers to *independent* changes in all six
literal field and swap quadratures, including initially absent entries
and departures from exact ties. A joint box varies the physical head
cost and all six weak coefficients simultaneously. All bounds concern
the leading symbol.

| Physical point | Nominal minimum pair chord | Minimum absolute slope in $\tau$ | Fixed-$\Delta$ weak halfwidth in $\tau$ | Joint $\Delta$ halfwidth | Joint weak halfwidth in $\tau$ | Pair chord throughout the joint box |
|---|---:|---:|---:|---:|---:|---:|
| Tied integer $n=3,\Delta=4/27$ | >.04634713 | >$2.86569\times10^{-5}$ | $7.5\times10^{-8}$ | $6.3\times10^{-9}$ | $3.7\times10^{-8}$ | >.015 |
| Small integers $n=3,\Delta=6/31$ | >.05644837 | >$3.31510\times10^{-5}$ | $1.1\times10^{-7}$ | $2.7\times10^{-8}$ | $5.5\times10^{-8}$ | >.017 |
| Field free $n=3,\Delta=1/16$ | >.05061181 | >$1.52738\times10^{-4}$ | $4.4\times10^{-7}$ | $1.1\times10^{-9}$ | $2.2\times10^{-7}$ | >.016 |
| Six balanced quadratures $n=3,\Delta=1/4$ | >.04108123 | >$1.07116\times10^{-5}$ | $2.5\times10^{-8}$ | $1.7\times10^{-8}$ | $1.2\times10^{-8}$ | >.013 |
| Single swap $n=2,\Delta=1/2$ | >.24179582 | >$1.31625\times10^{-4}$ | $2.6\times10^{-6}$ | $5.3\times10^{-6}$ | $1.3\times10^{-6}$ | >.057 |

[roots.json](roots.json) gives rational brackets, enclosures of the
signed orthonormal eigenvalue slopes, the subtracted vacuum constants and
the mass and coefficient budgets. Momentum is per selected cell. The
velocity in microscopic site coordinates equals the table slope times
$(n+1)\tau$. These are sufficient perturbation radii. The proof does
not locate the boundary of a stable region.

## Independent physical reduction

Each cell uses the seven physical letters L0,L1,R0,R1,W,A,B. The port
maps WW to BA minus AB at touching endpoints. The conversion exchanges
AR1 with BR0. Every head executes the same unit walk on the clock,
except that A picks up a minus sign on crossing a 1. For fixed payload
bits and head positions, the product of parities of the bits already
crossed by each A gauges the walks to the unsigned open path. The
signed Green matrix in a fixed physical word block is therefore its
parity conjugation of

```
R = [2m I - adjacency(path) ⊗ I - I ⊗ adjacency(path)]^-1.
```

[literal_reduction.py](literal_reduction.py) factors this scalar
matrix by exact LDL transpose over the relevant quadratic field.
It applies each physical port to the vacuum or a single payload, uses
the signed propagator, and applies the physical AR1/BR0 conversion to
the bit immediately right of each head. The negative $R$-Gram of
these vectors gives the order-$g^2$ reduced operator. The calculation
checks cancellation of its combined one-cell onsite matrix exactly.
Its left-right block is $T$, before multiplying by $\tau$. The same
procedure reproduces every published mass-two hopping fraction for
$n=2,3$. For $n=2,3,4$ at the new costs it works respectively in
$\mathbb Q(\sqrt2),\mathbb Q(\sqrt5),\mathbb Q(\sqrt3)$.

The Gaussian reduction on the full two-cell Fock space follows from
the same rules. Write $x=R|n,0\rangle$,
$U_i=(\Pi_i\otimes I)x$, $V_j=(I\otimes\Pi_j)x$, where the vertex
$i<n$ puts the head immediately before bit $i$. Let $P_L$ be the
left-payload parity, $a_i$ the fermion of the left cell, and
$b_j=P_L c_{Rj}$ the global right fermion, with $c_{Rj}$ using the
within-right-cell Jordan–Wigner convention. In the common real walk
gauge the AB source is $-P_L$ and BA has coefficient $+1$. Applying
the one conversion produces the two possible intermediate channels

```
O_BB = P_L (sum_i U_i a_i + sum_j V_j b_j),
O_AA =      sum_i U_i a_i† - sum_j V_j b_j†.
```

For example A→B removes the bit, multiplying by its within-cell prefix
parity. The left AB contribution to BB is $-a_i P_L=P_La_i$. The
right BA contribution is $c_{Rj}=P_L b_j$. B→A creates the bit
and gives the two AA terms. After forming
$-O_{BB}^\dagger R O_{BB}-O_{AA}^\dagger R O_{AA}$, the real
symmetric matrices $U_i^TRU_j$ and $V_i^TRV_j$ and the canonical
anticommutators cancel all same-cell one-body terms. A scalar and the
cross hopping $T_{ij}=-2U_i^TRV_j$ remain. This uses equal real
carrier masses, the signed A walk and the stated antisymmetric port.
Thus changing the common mass preserves the full-Fock Gaussian
identity. No higher order or finite-port many-cell remainder is
bounded by this identity.

The weak physical terms are projected separately. For each neutral head
position and each one-bit word, [certify.py](certify.py) reads the
occupied L or R side and attempts the literal leftward bit swap on a
same-side pair. It averages these entries with the clock probabilities.
For general occupations the swap is the adjacent fermion bilinear,
since no other bit lies between its endpoints. The band is the
orthonormal-code matrix $H(k)=M+e^{ik}T+e^{-ik}T^T$ in units $\tau$.

## Root, velocity and mass certificates

Use $t=\tan(k/2)$ and $N(t)=(1+t^2)H(k)$. Its entries have degree
at most two. We reconstruct $D(t)=\det N(t)$ and the sum $C(t)$ of
principal minors of size $n-1$ by exact interpolation over consecutive
integer values of $t$. Two additional rational interpolation points
are checked directly. The degree of $D$ is $2n$. Each of $2n$
disjoint rational intervals has opposite strict endpoint signs in the
quadratic field, which exhausts the degree and proves simplicity. The
coefficient at degree $2n$ excludes $k=\pi$. The midpoint of each
interval maps to the exact unit-circle point
$(1-t^2+2it)/(1+t^2)$. The derivative modulus $2/(1+t^2)$
bounds a disc enclosing each root, and the product discs bound every
pairwise chord, including multiplication of a root by itself.

At an isolated zero the product of the other eigenvalues is
$C(t)/(1+t^2)^{n-1}$. Differentiation gives the physical velocity

```
d epsilon/dk = D'(t)/(2 C(t)).
```

The derivative is evaluated by rational interval Horner arithmetic on
the root boxes. All velocity intervals exclude zero.

For widened root brackets, the endpoint spectral gap is at least
$|\det H|/\|\operatorname{adj}H\|_F$. This gives a certified margin
for a Hermitian perturbation at each endpoint. If every physical field
or real/imaginary swap quadrature moves by at most $e\tau$, the
diagonal entries move by at most $e$ in normalized units. Adjacent
off-diagonals move by at most $\sqrt2 e$ times the probability that
the two bits are on the same physical side of W. Taking the maximum
absolute row sum gives the weak cost in the output.

For a common mass change the neutral clock and $\tau/P$ stay fixed.
The positive open-grid Green function obeys $R'=-2R^2$, entrywise
negative for $m>2\cos(\pi/(n+2))$. The nonnegative $U_i,V_j$
decrease entrywise. Hence every $T_{ij}=-2U_i^TRV_j$ increases with
$m$. The audit computes $T$ again from literal words at the two
*exact* mass endpoints. The maximum row sum of
$|\delta T|+|\delta T|^T$ bounds the change of the Bloch matrix at
all momenta. The mass and weak bounds together stay below every
endpoint gap, so inertia and all bracket signs persist. The same
pair-disc proof holds throughout each joint box.

## Independent four-flavour exclusion

At $n=4,\Delta=1/16$, with zero fields and
$\kappa_L=x+3iy,\kappa_R=-5iy$ for arbitrary real $x,y$, the
leading Bloch determinant cannot have eight unit-circle roots.
[obstruction_n4.py](obstruction_n4.py) rebuilds the physical hopping
and extracts the top three coefficients by determinant multilinearity
in the four rows. Normalize
$F(z)=\det(Tz^2+Mz+T^T)/\det T=z^8+a_7 z^7+a_6z^6+\cdots$.
The resulting coefficients are approximately

```
a7    = -31948.92187217 x - 8397.16354579 i y
Re a6 = 2240.14956353 - 3641813.05836844 x² - 60578378.58831073 y².
```

Eight unit roots would imply $|a_7|\le8, |a_6|\le28$ by elementary
symmetric sums. The separate bounds on $x$ and $y$ from the first
inequality force $\operatorname{Re} a_6>21849/10$ by exact rational
enclosure, contradicting the second. [obstruction_n4.json](obstruction_n4.json)
records the result. Different slopes of the two imaginary swaps,
untied real parts, extra fields, or different masses are outside this
two-real-dimensional obstruction.

### Necessary weak hierarchy for the sparse three-flavour pattern

Keep $n=3,\Delta=1/16$, zero fields, and exactly one nonzero real
swap quadrature in the original real-walk basis. Allow *both*
imaginary quadratures to vary independently. Six unit roots force
the weak real-quadrature ratio above **325** if the real part is
on LL and above **225** if it is on RR. The search researcher supplied
the coefficient inequality. The auditor rebuilt it from physical
signed-word hopping and multilinear row determinants.
[Independent calculation](sparse_necessary.py) and [bounds](sparse_necessary.json).

For normalized $\det[T+sM+s^2T^T]/\det T$, six unit roots imply
absolute bounds 6, 15 and 20 on the first three coefficients.
Write $x$ for the one real part and $p,q$ for the two imaginary
parts in $\tau$ units. The real part of the first coefficient
bounds $|x|$, as does the third coefficient. The latter is
real-linear in $x$, because the zero-diagonal three-site tridiagonal
$M$ has determinant zero, and the other middle terms are linear in
$M$ with real symmetric coefficient. The imaginary part of the first
coefficient gives $q=r p+e$ with $|e|$ bounded explicitly.
Substitution into the real second coefficient gives a constant and
four terms proportional to $x^2,p^2,pe,e^2$. If $|p|\le127/200$,
the exact row coefficients and the previous bounds force that second
coefficient above 15 in both cases. Therefore $|p|>127/200$ and the
lower bound on $|q|/|x|$ gives the stated ratios. The two field-free
swaps have a distinct basis-choice tradeoff under a nonuniform
charge twist, discussed below.

## Finite conversion check

**[Proved finite algebra.]** The following crossing counts are certified
at all twenty points for the **quadratic part** of the two-cell port
coefficient, exact in $g$ and at order $\lambda^2$. Every surviving
crossing is simple and all its unordered pair sums are distinct. For
the tied point at $g=1/512$ the minimum pair chord exceeds .04168401.
For the small-integer and balanced points at $g=1/128$ the chords
exceed .06071276 and .02096243 respectively. The field-free point at
$g=1/2048$ has chord above .02818616. Each of the four three-flavour
points has a strictly nonvanishing determinant for every momentum at
$g=1/32$. [Exact finite-conversion certificates](finite_certificates.json).

The manager's IAS calculation keeps the conversion strength $g$
exact at order $\lambda^2$. The two-cell active matrix $A+gC$
is positive for $|g|<\Delta$, since $A\ge2\Delta$ and each cell's
conversion is a matching of norm at most one. Set $R_g=(A+gC)^{-1}$.
For the physical port source $S$ with the overall $\lambda$
removed, write $y_1=C R_0 S$, $y_2=C R_0y_1$.
Applying the symmetric resolvent identity twice gives

```
−Sᵀ Rg S = −Sᵀ R0 S − g² y1ᵀ R0 y1 − g⁴ y2ᵀ Rg y2.
```

Both odd contractions vanish because a conversion exchanges the AB/BA
and AA/BB species subspaces, while $R_0$ preserves each. The physical
source already contains $w_0$ from its two neutral endpoints. Dividing
the two nonscalar terms by $g^2w_0^2$ gives the leading term and the
finite-conversion correction in $\tau$ units. The physical background
is order $\lambda^2 g^2$ and enters linearly at this port order.

[check_finite.py](check_finite.py) independently builds the physical
zero- and one-payload charge sectors. Their largest total dimension is
448, and the largest individual species block is 256. For the AB/BA
and AA/BB walk blocks $A_e,A_o$, the conversion $C_{oe}$, and the
bare endpoint source $S_e=S/w_0$, the exact nonscalar Schur expression
including its vacuum constant in $\tau$ units is

```
Y = C_oe A_e^(-1) S_e,
−Yᵀ [A_o − g² C_oe A_e^(-1) C_eo]^(-1) Y.
```

The audit subtracts the vacuum constant, projects the two physical
fields and swaps, and finds the ordinary scalar determinant polynomial
by Fourier interpolation. It uses neither the IAS sparse resolvent
implementation nor its generalized-eigenvalue linearization. Across
the five inputs, the independent and IAS finite momenta agree within
$5.93\times10^{-11}$, the Schur residuals are below
$5.95\times10^{-15}$, and the IAS leading physical eigenvalue slopes
agree with the exact audit within $3.05\times10^{-15}$.
[Case-by-case check](finite_check.json).

| Quadratic part at order $\lambda^2$ | $g=1/32$ | $1/128$ | $1/512$ | $1/2048$ |
|---|---:|---:|---:|---:|
| Tied integer $n=3$ | 0 | 4 | 6 | 6 |
| Small integers $n=3$ | 0 | 6 | 6 | 6 |
| Field free $n=3$ | 0 | 0 | 2 | 6 |
| Six balanced quadratures $n=3$ | 0 | 6 | 6 | 6 |
| Single swap $n=2$ | 4 | 4 | 4 | 4 |

The actual finite-conversion operator has higher-degree fermion terms.
The IAS full-Fock local interaction norms and leading lift residuals
are retained in the check file. This audit independently computes and
certifies the vacuum and one-particle portions.

### Exact a posteriori enclosure

[finite_certificate.py](finite_certificate.py) builds the charge-zero
and charge-two physical words. Let $A_g=A+gC$ and now take
$Y=C R_0 S_e$ with the bare endpoint port. In units $\tau$, after
removing the order-$g^0$ scalar, the relevant operator in each
charge sector is exactly $-Y^T A_g^{-1}Y$. The signed-word green
function gives $Y$ in the real quadratic field. The sparse solver
proposes columns $Z$, rounded to integers times $2^{-48}$. Set
$R=Y-A_gZ$. Direct expansion gives

```
−Yᵀ Ag^(-1) Y = −Yᵀ Z − Zᵀ R − Rᵀ Ag^(-1) R.
```

The first two terms are computed exactly. If the residual has $d$
rows and $c$ columns, the last term lies in $[-\eta I,0]$ with
$\eta=dc\,\max_{i,j}|R_{ij}|^2/[2(\Delta-|g|)]$. Its lower bound
uses the microscopic gap of the full charged pair. The code evaluates
every residual entry in the quadratic field and takes rational
enclosures. Subtracting the vacuum scalar from the single-payload
block gives an error of norm at most $\max(\eta_0,\eta_1)$
because both errors are negative semidefinite. The map
$V(k)=[I,e^{ik}I]^T$ from one cell to the pair obeys
$\|V(k)\|^2=2$. Consequently the Bloch matrix is enclosed in norm
uniformly by $2\max(\eta_0,\eta_1)$, below $9\times10^{-24}$ in $\tau$
units for every case. No interval guarantee for the sparse solver
itself is needed.

For a full $2n$ crossings, rational sign brackets of the variational
matrix exhaust the maximum degree. Their endpoint gaps exceed the
error bound, so the true matrix has all the same bracket signs. For
partial or zero counts the two Cayley charts $|t|\le1$ at phases
$z(t)$ and $-z(t)$ cover the circle. If the matrix error is $e$ and
the variational Bloch norm is bounded by $B$, the determinant error
is at most $d=(B+e)^n-B^n$. The numerator error on a chart is at
most $2^n d$. The difference of determinants is a trigonometric
polynomial of degree at most $n$, each of whose Fourier coefficients
is bounded by $d$. Its $k$ derivative has norm at most $n(n+1)d$.
The chain rule therefore bounds the chart numerator derivative error
by $2^n n(n+2)d$. Interval Horner arithmetic on a subdivision of
both charts excludes zero or proves strict monotonicity with certified
endpoint signs on each piece. This counts all the actual roots,
including the two intermediate nonextremal cases.

The output provides additional broad sign-change brackets, a rational
floor for the **actual** endpoint spectral gap after the matrix error,
and a pair-chord floor for every point with crossings. For full
$2n$ cases a further uniform Bloch perturbation below that endpoint
floor preserves the crossing and separation statements within the
nearest-neighbour quadratic family. For partial counts it preserves
at least those bracketed crossings, while excluding additional roots
requires the complement and derivative estimates as well.

The independent source review also checks the manager's joint
finite-conversion box. Differentiating $F=-Y^T A_g^{-1}Y$
uses $\|Y\|\le\sqrt2/d$ and $\|\partial_\Delta Y\|\le\sqrt2/d^2$
when $\Delta\ge d>h\ge|g|$. The vacuum subtraction and Bloch
embedding cost at most four. On the definite species-parity source,
$D=R_0^{1/2} C R_0^{1/2}$ enters the resolvent through
$(I-g^2 D^2)^{-1}$. These inequalities give both derivative rates
in the manager's calculation. The normalized weak coefficients
vary also through $(g_0/g)^2$ at fixed absolute physical amplitudes.
For the tied point at $g_0=1/512$, changing $\Delta$ by at most
$7\times10^{-13}$, $g$ by at most $1.4\times10^{-11}$ and all
six physical weak entries independently by at most
$3.4\times10^{-9}\tau_0$ keeps the full six-root count and pair
chord above .014. The total normalized symbol motion is below
$8.16\times10^{-8}$ against the certified endpoint gap
$1.1\times10^{-7}$. [Finite-conversion boxes](../constraints/finite_boxes.json).

## Phases, physical scale and scope

A site-independent diagonal change of the seven physical basis phases
fixes the LL and RR swap matrix units individually. Source and target
contain the same two letters in opposite order. Even independent
site-by-site diagonal phases cannot make the swaps real while all the
original walks and conversion stay real. Modulo $\pi$, comparing the
A and B walks makes $\theta_{j,B}-\theta_{j,A}$ independent of $j$.
The conversion then fixes
$\theta_{j+1,R1}-\theta_{j+1,R0}=\theta_{j,B}-\theta_{j,A}$.
Subtracting the walks on bit 0 and bit 1 gives the same constant
for $\theta_{j,L1}-\theta_{j,L0}$. Both swap phase changes vanish
modulo $\pi$.

The separate physical-coefficient audit allows the other walks and
ports to acquire phases. Its charge twist shifts *both* swap phases
by the same angle, while the relative phase stays invariant. Direct
substitution in the seven-state transitions verifies that result.
For twist angle $\theta=\pi/8$, the finite periodic equivalence
requires chain length a multiple of 16. The twist can redistribute
the tiny sparse-point Cartesian coefficient into additional real
quadratures on existing Hermitian supports. It cannot change the
relative swap phase or the small full-bond scale $P\ll1$.

The zero-port selection proof assumes $\Delta>|g|$, the correct
cell-length plateau, and a weak background below the density margin.
The coordinator's separate nonzero-port comparison selects the
target cell pattern on compatible finite rings when its explicit
margin is positive. The physical researcher evaluated the
interior-plateau margin for the rational chemical potentials used
here. Both results apply to the original seven states with $K=0$.
An all-orders interacting microscopic match, dressed Fermi slopes
and a compact unitary CFT remain open. These certificates concern
finite members. [Nonzero-port comparison](../../d7_campaign_20261129/NONZERO_PORT.md)
and [rational plateau budgets](../physical/README.md).

## Reproduction

Run these commands from the audit directory using the Python standard library.

```sh
python3 certify.py candidates.json --output roots.json
python3 obstruction_n4.py
python3 sparse_necessary.py
```

The five seed certificates together took 4.97 seconds and the independent
four-flavour exclusion took 0.50 seconds on the local machine. Only
9-, 16- and 25-dimensional clock matrices were factored. No full-Fock
cluster diagonalization or local many-body search was used. All source
and inputs for the independent audit are in this directory.

The finite-conversion comparison additionally requires NumPy, SciPy and
the manager's IAS JSON. Run
`python3 check_finite.py <finite_conversion.json> --output finite_check.json`
from this directory. The separate charge-sector calculation took 0.17
seconds with one BLAS thread.

Run `python3 finite_certificate.py` independently to regenerate all twenty
exact finite-$g$ certificates from the local physical definitions. It
requires NumPy and SciPy as proposal generators. The mathematical
checks use standard-library rationals and quadratic-field arithmetic.
The full twenty-point run took 6.87 seconds with one BLAS thread.
