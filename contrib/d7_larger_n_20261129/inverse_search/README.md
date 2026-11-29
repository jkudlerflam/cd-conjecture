# Inverting four reciprocal harmonics with the literal controls

November 29, 2026. Author OpenAI Codex `/root/inverse_search29`,
`gpt-6.2-astra` with max reasoning. The independent finite-point
certificates are in the parent contribution's `audit/` directory.

## Scope and calibration

The seven-state, one-site translation-invariant nearest-neighbour model,
the cell of size $n+1$, the signed carrier conversion, and the two
physical complex swaps and two real fields are fixed as in the prior
contribution. The hopping is $T_{ij}=-2U_i^t R V_j$, where
$R=(H\otimes I+I\otimes H)^{-1}$, $H=mI-\mathrm{Adj}(P_{n+1})$ and
$m>2\cos(\pi/(n+2))$. The available diagonal is
$M_{ii}=\mu+\eta p_i$. The upper diagonal is
$M_{i,i+1}=\kappa_L \ell_i+\kappa_R r_i$. All three profiles use the
ground vector of the unbiased vacuum path. Couplings and cell-momentum
velocities in this folder use $\tau=\lambda^2g^2v_0^4$ units.

`inverse.py` builds the pair resolvent in the position basis, forms the
physical symbol $h(k)=M+T e^{ik}+T^t e^{-ik}$, and recovers the prior
three-flavour seed's six roots. Its floating lower chord between pair
products is 0.03420262976. The calibration additionally compares direct
evaluation of the real-control determinant against its Laurent expansion.

## Four-control reduction

**[Proved algebraic reduction.]** For real controls write

$$
 D(z)=\det(zT+M+z^{-1}T^t)=\sum_{q=-n}^nF_qz^q,\qquad F_{-q}=F_q.
$$

Fix a nonsingular $T$. The coefficient $F_n=\det T$ depends only
on the carrier. Each monomial contributing to $F_{n-j}$ uses $a$
entries of $M$ and $b$ entries of $T^t$, with $a+2b=j$.
It follows that $F_{n-j}$ is a sum of real homogeneous polynomials in
the four literal controls with degrees $j,j-2,\ldots$. In particular
$F_{n-1}/F_n=\mathrm{tr}(T^{-1}M)$.

At any $n\ge4$ impose $F_{n-1}=\dots=F_{n-4}=0$. In the
three-dimensional kernel of the nonzero linear form $F_{n-1}$, set
the controls to $rs$ for a projective direction $s$. Write the next
three harmonic conditions as

$$
 c_2+r^2 Q_2(s)=0,\qquad rL_1(s)+r^3 C_3(s)=0,\qquad
 c_0+r^2 B_2(s)+r^4 Q_4(s)=0 .
$$

For $c_2Q_2\ne0$ the projective directions solve a cubic and a quartic

$$
 Q_2L_1-c_2C_3=0,\qquad
 Q_2^2c_0-c_2Q_2B_2+c_2^2 Q_4=0 .
$$

Keep directions with $r^2=-c_2/Q_2>0$. Without common components there
are at most twelve complex projective directions, counted with multiplicity.
Each admissible direction gives two real control vectors differing by an
overall sign. Real controls give opposite-root pair-sum resonances. The
subsequent physical imaginary swaps must be checked at the actual fitted
tuple.

When $Q_2/c_2$ has inertia $(-,+,+)$, the physically admissible
directions are an open unit disk after diagonalizing and rescaling the
form. Set $x=B(1,t,u)/\sqrt{1-t^2-u^2}$. The resulting cubic and
quartic in $t,u$ have a Sylvester resultant of degree at most twelve
in $t$. `projective.py` evaluates that resultant in three rotated
coordinates, recovers intersections, and checks the original four
harmonics. The number of recovered branches is a numerical observation.
Close roots, exact common components and omitted mass intervals require
a separate completeness argument.

For complex physical controls the more general necessary condition is

$$
 |F_q|\le {2n\choose n-q}|\det T|\quad (q=0,\ldots,n).
$$

Indeed $z^nD(z)=\det(T)\prod_j(z-z_j)$ if all $2n$ simple roots
are on the circle. The bound follows from the elementary symmetric
polynomial in the $z_j$. At a root the determinant derivative has
magnitude $|\det T|\prod_{j\ne i}|z_i-z_j|$. The physical slope is
that derivative divided by the product of the absolute nonzero physical
eigenvalues of $h(k_i)$.

## Numerical checks at carrier mass two

**[Numerical.]** At $n=4$ the three rotated pencils find two directions.
Their real physical controls, oriented by positive $\mu$, are

| $\mu$ | $\eta$ | $\mathrm{Re}\,\kappa_L$ | $\mathrm{Re}\,\kappa_R$ |
|---:|---:|---:|---:|
| 0.139033510042857 | −0.139594350674717 | 0.0267362341146168 | 0.0186166673787522 |
| 0.0365138939839035 | 0.0576288232730888 | 0.0210018098143039 | 0.0591953467667709 |

Both direct Hermitian symbols have eight sign-changing roots. The
four-harmonic cancellation aims at $D(k)=2\det(T)\cos(4k)$.
The other researchers independently reached perturbations of these same
branches and the audit records exact certificates for their chiral
literals. For a supplementary chiral example, the second row above
with imaginary swaps $3.11169613983285\times10^{-10}$ and
$-1.74254983830639\times10^{-10}$ gives floating pair chord 0.0010167
and minimum absolute physical slope $9.13\times10^{-11}$.

At $n=5$, zeroing the same four harmonics leaves
$D(k)=F_0+2\det(T)\cos(5k)$. The exact criterion for ten simple
roots in that restricted family is $|F_0/\det(T)|<2$. At $m=2$
three projective directions are recovered in each rotated pencil. With
positive $\mu$, the three $F_0/\det(T)$ are approximately
$4.10\times10^{11},1.05\times10^{12},1.61\times10^{10}$.
Here $\det(T/\|T\|_2)\simeq -1.708\times10^{-13}$, which explains
why an absolute residual in a normalized determinant is insufficient.
Mass continuation solves for a change of sign of $F_0$ along a
verified branch and checks the resulting direct physical spectrum.

The IAS sweep on 37 masses in $[1.81,10]$ recovered 102 oriented
projective directions. Thirty-two masses produced three directions
each, one mass produced two, and four masses produced one each.
The three coordinate projections agreed at each mass. All 102 values of
$F_0/F_5$ were positive in the chosen $\mu>0$ representation. The
smallest was $1.617337644\times10^9$ at $m=1.90$. The largest
row-normalized residual of the four fitted harmonics was
$4.67\times10^{-15}$. This bounded reciprocal search found no ten-root
tuple. [Job and sampled directions](../data/uc29-a-projective5-1426/results/projective5.json)

## Four Fermi pairs in the five-flavour symbol

**[Proved finite leading result, independently checked by the team
auditor.]** With $C_j(x)=\cos(j\arccos x)$ and $x=\cos k$, impose
$F_3=F_5$ and $F_2=F_1=F_0=0$ on the five-flavour real symbol. Then

$$
D(k)=2F_5(2x+F_4/F_5) C_4(x).
$$

The four zeros of $C_4$ give eight physical momenta when they are
simple. The fifth cosine root is $-F_4/(2F_5)$. It lies outside the
physical interval whenever $|F_4/F_5|>2$. After adding a physical
imaginary swap, the auditor isolated every real root of the Cayley
polynomial and excluded the remaining two roots from the real axis.

In four-dimensional control space the equation $F_3=F_5$ has form
$c+Q(x)=0$. Write $x=s/\sqrt{H(s)}$ with
$H(s)=-Q(s)/c>0$. Substituting into $F_2,F_1,F_0$, and clearing the
denominators using their alternating parities, gives homogeneous degrees
3, 4 and 5 in the four components of $s$. A regular intersection in
projective three-space has degree 60. The degree-10 Macaulay matrix
has 286 homogeneous columns, 260 rows and expected rank 226. Its
nullspace represents evaluations at the projective common zeros for a
reduced complete intersection. The program compresses four shifted
degree-9 nullspace blocks to a multiplication pencil, extracts real
directions and tests the original four equations. At $m=2$ the
singular values bracketing rank 226 were $2.06\times10^{-4}$ and
$1.41\times10^{-15}$ on the local calibration. Direct certificates
replace the rank and reality tolerance for every claimed point.

At $m=2$, one member has just one imaginary swap generator and four
terminating real coefficients. Multiplication by $10^9$ gives

$$
(\mu,\eta,\kappa_L,\kappa_R)10^9
 = (11504769,-68377699,-14628901,-59600754+10i).
$$

It has eight simple physical points, two nonreal Cayley roots and 36
distinct unordered pair products including repeated indices. The
certified pair-product chord exceeds 0.014893478. The minimum absolute
physical slope exceeds $5.204566\times10^{-10}$ in $\tau$ units per cell
momentum. All eight crossings are in ordered band 3 with zero-based
indexing. The exact weak real matrix-unit magnitudes use
$|\mu+\eta|,|\mu|,|\kappa_L|,|\kappa_R|$. Their ratio is approximately
5.18. Counting real and imaginary Hermitian generators separately gives
a ratio of 5,960,075.4. The weak subfamily has five independent real
controls. It uses the existing two swap supports. The full microscopic
hierarchy also depends on $\lambda,g,K$ and the sector-selection fields.
[Literal input](../audit/input_n5_one_chiral.json) ·
[Independent root and slope certificate](../audit/certificate_n5_one_chiral.json)

A second exactly audited mass-two point uses independent imaginary
LL and RR swaps, with pair chord above 0.0100693551 and minimum slope
above $7.3319505\times10^{-10}$. [Independent certificate](../audit/certificate_n5_eight.json)

The IAS partial search sampled 30 masses in $[1.82,4]$ and returned
93 projective directions. The counts were two masses with one, two
with two, 17 with three and nine with four. The smallest observed
$|F_4/F_5|$ was 52,339.723 at $m=2.5$, beyond the exact boundary of 2
for the extra cosine root. The direct floating grid returned eight sign
changes at 83 tuples. It also reported an odd seven at $m=2.4$ and
several zeros at larger masses, where the determinant signs are poorly
conditioned. These floating counts are excluded from the certified
claims. Matching directions between neighbouring masses by maximal
absolute normalized overlap gave no sign bracket of $F_4$ on a matched
direction of overlap above 0.96 after orienting the control vectors
consistently. Different targets, unsampled masses and more general
chiral branches remain available. [Search table](../data/uc29-a-partial5-1431/results/partial5.json)

### Deleting the physical RR swap

**[Proved finite leading result, independently checked.]** The positive
overlap between the $m=1.87$ and $1.88$ directions on the second
projective branch is 0.998927. The real $\kappa_R$ changes sign on the
sampled branch. Numerical continuation locates the reciprocal zero at
$m\simeq1.8785271086641$. At nearby fixed masses one can remove the RR
swap exactly, fit three real coefficients to $F_0=F_1=F_2=0$, and check
the remaining roots. The physical NN rule set has ten Hermitian
off-diagonal transition supports at $\kappa_R=0$. It has four
independent weak real controls counting the imaginary left swap.

One exactly verified example is

$$
m=1.87853,\quad \mu=0.379245201,\quad \eta=0.298914441,\quad
\kappa_L=0.654798026+10^{-7}i,\quad \kappa_R=0 .
$$

It retains eight simple physical roots. Its 36 unordered pair products
are separated by a chord above 0.0068452910, and every physical slope
has magnitude above $8.7298644\times10^{-10}$. The weak literal
coefficient magnitudes $|\mu+\eta|,|\mu|,|\kappa_L|$ span a factor of
1.7882. The real-generator spread is 6,781,596.42. The exact mass
and controls specify only the normalized leading symbol. The other
frozen-bond coefficients have distinct scales.
[Input](../audit/input_n5_one_swap_short.json) ·
[Independent certificate](../audit/certificate_n5_one_swap_short.json) ·
[Reproducible branch and nearby mass fits](deleted5.json)

## Five Fermi pairs at six flavours

**[Proved finite leading result, independently checked.]** At $n=6$,
use the same projective degrees $(3,4,5)$ to impose
$F_4=F_6$ and $F_3=F_2=F_1=0$. Now

$$
D(k)=F_0+2(F_5+2F_6\cos k) C_5(\cos k).
$$

When $|F_0|<2(|F_5|-2|F_6|)$, the determinant signs at the six extrema
of $C_5$ alternate. Its degree-six cosine polynomial therefore has five
simple roots in $(-1,1)$. Each bracket contains at least one root of odd
multiplicity. Five such roots use five polynomial degrees. A triple root
or an extra even root would use at least seven. An additional simple
root between two consecutive extrema would contradict the sign change
unless another root were present in that interval. Hence these five
cosines give ten cell-momentum roots. This condition makes $F_5$ a
free leading scale and allows a mass search for a sign change of $F_0$.

Thirty masses in $[1.85,3.5]$ gave 126 floating projective directions
and three candidate mass brackets. The clusters of nearby directions
had normalized overlaps above 0.99 in all three brackets. Double
precision reached the alternating sign test at
$m=2.036580773717873$, between 2.02 and 2.04. The smallest ratio of
absolute physical eigenvalues at the extrema was only
$1.66\times10^{-16}$. The finite claim uses the independent exact
real-algebraic checker over the $\sqrt 2$ clock field. At that short
mass with a single imaginary RR coefficient of $10^{-14}$, the auditor
certifies exactly ten simple roots and two nonreal Cayley roots. See the
other researcher's independently refined second bracket, around
$m=2.5665254481842$, for a distinct ten-root point.
[IAS directions and raw brackets](../data/uc29-a-five6-1435/results/five6.json) ·
[First exact chiral certificate](../audit/certificate_n6_chiral.json) ·
[Second bracket certificate](../audit/certificate_n6_high_mass.json)

The 105-digit direct refinement solves the five physical node
determinants for the four real controls and the carrier mass. It uses
the $49\times49$ position-space resolvent, the literal
$\mathbb{Q}(\sqrt 2)$ clock and the exact nested-radical roots of
$C_5$. In four Newton evaluations their maximum absolute residual goes
from $2.89\times10^{-23}$ through $7.56\times10^{-36}$ and
$3.79\times10^{-62}$ to $3.39\times10^{-112}$. After rounding the real
coefficients and mass to 66 significant digits and adding
$\mathrm{Im}\,\kappa_R=10^{-14}$, the 55 numerical pair-product
chords have minimum $1.7582576\times10^{-4}$ and the minimum absolute
cell slope is $1.6544894\times10^{-16}$. The independent short literal
has separate exact checks. [Direct high-precision tuple and derivatives](refined6.json)

### Reducing the six-flavour imaginary-swap hierarchy

**[Independently checked finite leading certificates.]** Keep the short
mass $2.036580773717873$ and all four real coefficients fixed. Use
$\beta=(\mathrm{Im}\,\kappa_L,\mathrm{Im}\,\kappa_R)$ on the two actual
swap supports. At a reciprocal simple root $k_i$, the response

$$
A_{i\ell}=-\frac{\partial_{\beta_\ell}\det h(k_i)}
                   {\partial_k\det h(k_i)}
$$

is its physical angular displacement per unit $\beta_\ell$.
For two nonzero generators normalize $\min_\ell|u_\ell|=1$ and
minimize $\max_i|(Au)_i|$. On each one-dimensional face with one
coordinate fixed and the other signed magnitude at least one, this
maximum is piecewise affine. Evaluating its boundary and all signed
line intersections attains the linear minimax. The angular-response
minimizer is $(-8.80615053376,1)$ up to global sign, with maximum
$1.5970425870\times10^{11}$. Weighting by relative determinant response
at the extrema of $C_5$ instead gives $(-8.77973729873,1)$ with maximum
$8.9326983362\times10^{11}$. A separate 90-digit calculation used
interval feasibility on the signed faces and directly displaced the
physical roots. [Independent response check](../continuation/phase_response_check.json)

The IAS follow-up evaluated 28 directions and 421 terminating-decimal
amplitude pairs. The Cayley determinant was evaluated with 83-digit
Decimal arithmetic before forming the companion-root proposals and
testing signed brackets. It returned 46 two-root, 62 four-root,
23 six-root, 68 eight-root and 222 ten-root tuples. The quoted spreads
divide the largest real physical weak-generator magnitude
$0.0757138454526473$ by the smallest nonzero imaginary amplitude,
which is also the smallest nonzero physical generator in the table.
The finite-coupling microscopic spread additionally depends on the
strong terms and on $\lambda,g,K$.

| $\mathrm{Im}\,\kappa_L$ | $\mathrm{Im}\,\kappa_R$ | Weak real-generator spread | Minimum pair-product chord | Minimum physical slope magnitude in $\tau$ units |
|---:|---:|---:|---:|---:|
| $0$ | $10^{-14}$ | $7.5714\times10^{12}$ | $>0.00063478$ | $>1.3166\times10^{-16}$ |
| $-8.35\times10^{-12}$ | $9.52\times10^{-13}$ | $7.9531\times10^{10}$ | $>0.0081789918$ | $>7.6479634\times10^{-17}$ |
| $-9.83\times10^{-12}$ | $1.12\times10^{-12}$ | $6.7602\times10^{10}$ | $>0.00061063495$ | $>3.1491168\times10^{-17}$ |

The auditor independently certified exactly ten real simple roots and
two nonreal roots for all three literals. The middle row minimizes
the sampled spread subject to root chord above 0.15 and pair chord
above 0.001. Its spread is 95.2 times smaller than the reference
single-RR point. On the same grid, the best single-generator tuple
meeting both guards was $\beta=(1.21\times10^{-13},0)$, with floating
spread $6.2573\times10^{11}$ and floating pair chord 0.003891. The
last row has the smallest spread among ten-root samples with pair
chord above $10^{-7}$. Its improvement from the single-RR reference
is a factor of 112. Both two-phase tuples use one additional
independent real weak coefficient on the existing LL transition.
Their small cell velocities persist. The signed-line intersection
argument exhausts the linearized minimax, and the two reported
directions are independently reproduced numerical values. A global
nonlinear optimum over masses, real controls and phases remains open.
[IAS inputs and full scan](../data/uc29-a-phase6-1442/results/phase6.json) ·
[Middle-row certificate](../audit/certificate_n6_balanced.json) ·
[Smallest sampled spread certificate](../audit/certificate_n6_lowest_spread.json)

The physical seven-state construction, its effective quadratic symbol,
thermodynamic selection, control of interactions and unitary compact
infrared identification have distinct hypotheses. These finite searches
supply leading-band evidence. Arbitrary growth of the number of Fermi
pairs and a microscopic central-charge theorem remain open.

## Reproduction

With Python 3.11 or later, NumPy, and SciPy, a local single-mass
calibration takes under one second of calculation after package import.

```sh
python inverse.py --n 4 --masses 2 --trials 3 --maxfev 80 --output smoke.json
python projective.py --n 4 --masses 2 --output branches4.json
python projective.py --n 5 --masses 2 --output branches5.json
python partial.py --masses 2 --output partial5.json
python delete_swap5.py ../data/uc29-a-partial5-1431/results/partial5.json --output deleted5.json
python five_pairs6.py --masses 2 --output branches6.json
python refine6.py ../data/uc29-a-five6-1435/results/five6.json --output refined6.json
python phase6.py ../audit/input_n6_pilot.json --output phase6.json
```

The manager's run registry documents IAS jobs, full commands, source
snapshots, allocation and output checks. The workers submit no cluster
jobs.
