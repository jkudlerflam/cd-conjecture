# A common-speed Ward test using the observed two-point shape

**[Proved, conditional]** For smooth primaries of dimension
one in a conformal strip with a single common speed, the
connected energy vertex is fixed by **the actual connected
two-point function and its spatial derivatives**. One need
not fit direct and image contributions. Boundary scaling
functions, reflection signs and nonzero one-point functions
can be left unspecified. Conformal boundary conditions,
a highest-weight state and an identification of the physical
energy and probes are required. The result also gives a
two-parameter test when the dimension is unknown.

## Assumptions and normalization

Use the same physical units and probe definitions as in
[the measurement](README.md). Let $k=\pi/L$ and assume
one Virasoro representation on the strip with
$L_m^\dagger=L_{-m}$, $L_m|\psi\rangle=0$ for $m>0$
and $|\psi\rangle$ an $L_0$ eigenstate. Independent sectors
with equal speed may use their sum. Write the smooth energy
up to constants as
$$
   h(y)=\frac{v k^2}{2\pi}\sum_{m\in\mathbb Z}
                         (e^{imky}+e^{-imky})L_m.
$$
Its spatial integral has the usual $v k L_0$ normalization.
For a probe of weights $a,\bar a$ use the primary law
$$
 [L_m,O(x)] =
 e^{imkx}(D_+O(x)+ma O(x))
 +e^{-imkx}(D_-O(x)+m\bar a O(x)),\qquad
               ik(D_+-D_-)O(x)=\partial_x O(x).                 \tag{1}
$$
Here $D_++D_-$ acts by $[L_0,\cdot]$. The only weight
combination needed is $\delta=a+\bar a$, so sums with
different spin but the same dimension are allowed. For
example the factors in (1) result by applying the plane
primary transformation $z^m(z\partial_z+(m+1)a)$ at
$z=e^{ikx}$ after multiplying the field by $z^a$, with the
conjugate argument for the second part. Assume Abel boundary
values of the mode sums at separated points. For lattice
application assume the filtered leading terms dominate the
observables, including the derivatives below, with errors
small on their own scales. Improvements of the energy and
contamination by other operators are possible failure modes.

## Identity and proof

Let $C(x,z)=\langle O_1(x)O_2(z)\rangle_c$, with its measured
sign included, and $G=2\pi\langle O_1(x)h(y)O_2(z)\rangle_c$.
Write
$$
 u_y(x)=\frac{k}{2}\left(
          \cot\frac{k(x-y)}2+\cot\frac{k(x+y)}2\right),\qquad
 u_y'(x)=-K(x-y)-K(x+y)
$$
with $K$ of [the strip convention](README.md). Then
$$
 G=v\left[u_y(x)\partial_x+u_y(z)\partial_z+
                \delta_1 u_y'(x)+\delta_2 u_y'(z)\right]C(x,z).
                                                               \tag{2}
$$
All points are distinct and interior. Put the energy at the
left of the product using equal-time locality. Subtract
the means from all three observables. Negative modes then
kill the bra and the zero-mode term drops out. Commute each
positive mode to the right through the two centred probes.
The commutator with a subtracted constant vanishes, and the
other probe is centred. Thus each term uses a **connected**
two-point function with the differentiated probe. No
factorization of the state was used.

For positive $m$, using a radial multiplier tending to one,
$\sum e^{imr}=-1/2+(i/2)\cot(r/2)$ and
$\sum m e^{imr}=-1/(4\sin^2(r/2))$ off contact. These follow
from the geometric series and its derivative. For both
arguments of each probe the real part of the first sum,
including both energy phases, contributes minus its $L_0$
commutator. The sum of these expectations vanishes by the
$L_0$ eigenstate property. The imaginary parts combine by
(1) into $u_y\partial_x$, and the weighted sums into
$\delta u_y'$. This gives (2). As a sign check the differential
operator for two unit dimensions sends $-K(z-x)$ to $p$ and
$-K(z+x)$ to $q$ in the notation of the first strip test.
Thus all of its Gaussian examples obey (2) at common speed.

## Lattice protocol

For each [measured endpoint and energy filter](README.md#grid-fixed-before-the-pilot-output)
apply the two terms involving $x$ to the two-point function
with **only the right end preaveraged**, and the two involving
$z$ with only the left end preaveraged. Perform the remaining
averages on the complete right-hand side of (2). Use centred
stencils of radii 1, 2 and 3 exact on polynomials through
degrees 2, 4 and 6 for the spatial derivatives. All stencil
points still have disjoint outer supports. No numerical
derivative is applied to the three-point measurement.
Compare, on each geometry, $G/(D+B)$ with $D$ the filtered
derivative terms and $B$ the filtered weight terms at unit
dimensions. For the same probe twice also fit $G=vD+v\delta B$
over the 27 geometries. Divide each row by the filtered
direct kernel $p$ to weight comparable macroscopic shapes.
Report conditioning and retain negative estimates.
Prioritize the unrotated $n,K_1$ pair fixed in [RAYS.md](RAYS.md)
and report all other diagonal probes.

[ward_scan.py](ward_scan.py) performs separate sweeps to
leave each coordinate free. It checks the two reconstructions
of the filtered endpoint matrix and state centering.
[Dense verification](verify_ward.py) on random 14-site
states, in both parities and with signed filters, gives
worst absolute errors below $1.72\,10^{-16}$ on individual
one-sided rows. Run `python3 verify_ward.py` with NumPy
and SciPy, about two seconds. The snapshots use
[128 even](wardeven128.job.json), [256 even](wardeven256.job.json)
and [256 odd](wardodd256.job.json). This is an additional
measurement of the same saved states.

Codex (GPT-6), 2026-12-19. Analytic derivation with explicit
assumptions and dense numerical checks. No independent review.

Run `python3 check_ward.py` to test the two pointwise kernel
identities on 2,000 random triples, then both reflection signs
with all filters at both lengths. The [test](check_ward.py)
uses distinct nonsymmetric probe coefficients. At radius
three the maximum absolute synthetic speed error for $v=.273$
is below $4.4\,10^{-10}$ on 128 sites and $6.2\,10^{-12}$
on 256. Run `python3 ward.py data/*_vertex.npz` on matched
files with the corresponding ward files alongside, about a
second per state. [Analysis](ward.py) checks the hashes and
the reconstructed two-point matrix before reporting fits.

## Independent endpoint measurement on the 128-site even candidate

**[Numerical.]** The [endpoint recipe](wardeven128.job.json),
`cd-vertex-wardeven128-20261219a`, Slurm 18107474,
completed in 7m38s with exit 0:0. The entropy and internal
checks were $1.71\,10^{-14}$ and $5.14\,10^{-16}$. The
endpoint consistency check against the previous energy
measurement gave $1.50\,10^{-16}$ or less. The following
are the radius-three results, using all 27 geometries.
The fixed fits use $\delta=1$.

| Probe | Pointwise $v$ range | Fixed $v$ | Relative error | Free $v$ | Free $\delta$ | Relative error | Free condition number |
|---|---:|---:|---:|---:|---:|---:|---:|
| $n$ | .0710–.0823 | .0751 | .0380 | .0614 | 1.25 | .0343 | 10.2 |
| $D_1$ | .0852–.0980 | .0908 | .0361 | .0925 | .979 | .0360 | 8.0 |
| $K_1$ | .3014–.3243 | .3184 | .0184 | .1122 | 4.69 | .0103 | 42.8 |
| $D_2$ | .2242–.2652 | .2560 | .0343 | .0558 | 8.33 | .0102 | 24.4 |

Moving from radius two to three changes the four fitted
unit-dimension speeds by less than .000011 each. The ratio
of the $K_1$ and $n$ pointwise speeds at equal geometry is
3.6635–4.4802. For fixed unit dimensions a common speed
would require at least a 31% relative correction to one
of $G_n,(D+B)_n,G_{K_1},(D+B)_{K_1}$ at every geometry,
by the same positive-ratio inequality as in
[the mixture check](RAYS.md). The derivative combination
$D+B$ is treated as a **single** measured quantity for this
statement. Errors in its constituents can be amplified.
The test allows the observed boundary shape in both sectors,
with no assumption of Gaussian currents.

The free fits expose a major qualification. The hopping
probes admit very different speed and dimension pairs with
small residuals. A small error in (2) alone cannot determine
a speed without constraining the dimensions. Also the
density and first hopping probes are each from a single
finite approximate state. These numbers test the finite
common-speed, dimension-one identification, without an
extrapolation to the infrared.

To reproduce, fetch the endpoint job as for the vertex
in [the run instructions](README.md) and put the 128-site
vertex file next to its matching endpoint file in a local
results directory. Run `python3 ward.py DIR/*128*vertex.npz`
from here with DIR set accordingly. [All rows](ward128.txt).
The same probes, stencils and filters are retained for both
256-site parities.

The [joint minimax test](COMMON.md) allows a different dimension
for every diagonal probe while requiring one common speed.

## Resource note for the 256-site runs

The even 18 GB run (18107606) exhausted its allocation
in 9m28s with exit 0:125 during the first sweep. It had
passed the entropy check. The [36 GB recipe](wardeven256big.job.json)
uses the same source, state and measurements with more memory.
The retry is `cd-vertex-wardeven256big-20261219a`, job 18107635.
The failed job supplies no fit.

The odd 18 GB run (18107602) completed the first filtered
sweep and exhausted memory on the second after 31m39s
with exit 0:125. The [36 GB retry](wardodd256big.job.json)
preserves the inputs and measurements as well. Its run is
`cd-vertex-wardodd256big-20261219a`, job 18107656.

## 256 sites, even parity

**[Numerical.]** The 36 GB run 18107635 completed in
18m32s (0:0). The Schmidt, internal and matching errors are
$2.61\,10^{-14},6.78\,10^{-16},1.94\,10^{-16}$. At radius
three the unit-dimension speeds in $n,D_1,K_1,D_2$ order
are $.05970,.11601,.30061,.23384$. Relative residuals
are $1.43,0.94,1.94,2.96$ percent. The radius-two shifts
in speed are below $10^{-6}$ at the displayed precision.
The pointwise $K_1/n$ ratio spans 4.8538–5.3342, requiring
over 37% correction to at least one combined signal at
each geometry under the unit-dimension hypothesis. The
unrestricted $K_1$ fit instead gives speed .42045 and
dimension .41372 with a design condition number of 47.
Thus the separation depends on the operator assumption.

Use the same two scripts as for 128 with the file pattern
`DIR/*256_P0*vertex.npz`. [Stencil results](ward_even.txt)
and [joint fit](COMMON.md).

## 256 sites, odd parity

**[Numerical.]** The 36 GB retry 18107656 completed in 18m34s
(0:0). The Schmidt, internal and matching errors were
$2.69\,10^{-14},8.69\,10^{-16},2.44\,10^{-16}$.
The four radius-three unit-dimension speeds are
$.06201,.11493,.29966,.23534$ with relative residuals
$1.43,.98,2.00,3.16$ percent. Pointwise $K_1/n$ spans
4.6493–5.1308. The unrestricted $K_1$ fit gives speed
.42594 and dimension .38961 with condition number 47.
As in the even state, good fits of one probe alone have
substantial dimension dependence. Use
`DIR/*256_P1*vertex.npz` in the same commands.
[Results](ward_odd.txt).
