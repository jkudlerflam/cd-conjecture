# Seven states with fixed walls and an unbounded leading Majorana count

## Claim and status

**[Proved]** For every even $n\ge2$ there is a one-site
translation-invariant Hermitian nearest-neighbour spin chain on
$(\mathbb C^7)^{\otimes L}$ with the following properties.

* At fixed nonzero couplings on all sufficiently long rings with $n+3$
  dividing $L$, only the $n+3$ translated equally spaced **wall masks**
  minimize the unrestricted energy. A wrong mask costs a positive
  length-independent energy. The difference between full and single-mask
  free energy densities is exponentially small at low temperature.
* In a selected mask the local expansion through order $t^{10}$ gives
  $2n$ simple Majorana crossings with **no four-momentum coincidences
  except cancellations forced by reality**. The leading free theory has
  chiral Virasoro charges $c_L=c_R=n/2$ per origin. The elementary
  proof below covers $n=p-1$ with $p$ prime and $p>41$. The
  [all-even proof](../d7_all_even_20261218/README.md) also excludes
  every accidental integer relation for almost all controls.
* [Computer-assisted] The examples $n=14,16$ give free $c=7,8$ with
  independently variable intervals for the exchange and wall coefficient.

This brings fixed-coupling wall selection and unbounded nonresonant
**leading** mode count together at physical $d=7$. The earlier
[seven-state trimer](../d7_fixed_coupling_20261207/README.md) has more
leading modes per bit but mobile markers. The argument here uses a
different Hamiltonian and makes no claim about marker order there.

**Open.** The local error per cell is $O_n(t^{12})$. Its norm on the
whole ring need not be small compared with a level spacing. Establishing
the interacting Virasoro charge at fixed couplings would require a
thermodynamic matching and stability argument. There is no microscopic
counterexample claim. No common velocity is assumed.

## The bond

The seven orthonormal states are $0,1,A,B,X,P,Q$. The first two are
data, the next three are carriers and the last two are internal states
of a wall. Each physical site counts once. A wall projector commutes
with the Hamiltonian at **each** site. A four-valued charge with values
$(0,2,-1,1,-1,0,1)$ modulo four is conserved. On the data this
protects parity. The conversion flips both possible input bits.

Set $a=4$, $g=t$, $\lambda=t^4$, $\tau=t^{10}$, with $0<t\ll1$.
Take $0<w,\rho,\xi\le1$, $R>0$ and $u,\nu$ real. For $b=0,1$,
the table gives the amplitude of the directed matrix unit from the
input to the output. Include its Hermitian conjugate in every row.

| Input | Output | Amplitude |
|---|---|---:|
| $A b$ | $b A$ | $-w(-1)^b$ |
| $X b$ | $b X$ | $-R(-1)^b$ |
| $B b$ | $b B$ | $-R$ |
| $A b$ | $B(1-b)$ | $g$ |
| $P A$ | $P X$ | $-1$ |
| $0 P$ | $X Q$ | $1$ |
| $B P$ | $0 Q$ | $-i$ |
| $P 0$ | $Q A$ | $1$ |
| $P B$ | $Q 0$ | $\xi$ |
| $01$ | $10$ | $2iu\tau$ |

Add $-(1-\rho)R$ on $PB,BP,QB,BQ$. The one-site costs in the
stated order are
$$
 (0,0,a,a+2R,a+2R,\mu,\mu+\lambda^{-1}),\qquad
 \mu=2\lambda+(\nu-2a-2R)\lambda^2 .
$$
Share these costs equally over incident bonds. [Literal matrix](model.py)

The schedule has seven adjustable real inputs $t,w,R,\rho,\xi,u,\nu$
after fixing the common scale, prior to prescribing $u,\nu$.
For the examples there are 14 reversible transitions (28 directed
matrix units), four diagonal two-site projectors and five nonzero
one-site projectors in this basis. The two fast walks have equal
strength. The coefficient hierarchy remains severe. For example the
ratio between a B hop and the data exchange is $R/(2|u|t^{10})$,
equal to $2^{201}t^{-10}$ at the first displayed center. Both
terms change both sites and survive subtraction of constants and
telescoping terms. This lower bound on the microscopic spread is
separate from the very small physical velocities.

## Why the construction works

The [earlier eight-state bond](../d8_wall_band_20261204/DERIVATION.md)
sends both carrier species through separate express paths. Here the
A carrier has the only express path. The other carrier B propagates
rapidly with a nearly constant endpoint Green function. Using a
Majorana conversion makes each same-side second-order return scalar
separately. A relative phase $i$ in the pair source adds the two
cross terms. In the limit of fast propagation the one-site offset in
the two readouts gives a shifted binomial matrix. A triangular change
of basis reduces its zero condition to one tridiagonal determinant.

1. [Band proof](BAND.md). Derivation on all occupations, the binomial
   limit, simple crossings, pair-sum separation and Majorana counting.
2. [Sector proof](SELECTOR.md). Concavity of an endpoint inverse,
   the unit-strength wall rotation, uniform local matching, selection
   by cutting around defects and the thermal comparison.
3. [Finite certificates](FINITE.md). Exact parameters, interval
   proof, velocities, control widths and cross-checks.

## Reproducing and provenance

From this folder run

```sh
python3 structure.py
python3 words.py
python3 finite.py
python3 certify.py
```

[Dependencies](requirements.txt) are NumPy, SciPy and python-flint.
The first script checks the Pascal identities, endpoint bounds and the
local wall rotation. The four programs together take about six seconds locally.
[Saved output of the interval proof](certificates.txt)

Codex (GPT-6), 2026-12-18. Derived the construction and proofs, wrote
the numerical and exact checks, and compared the occupation and path
implementations. These are self-checks. No independent human review
is claimed.

[Fixed-coupling torus matching](../d7_torus_20261219/README.md)
now eliminates the auxiliary states in the selected partition
function, retaining a weak, even Grassmann interaction. The
parity-preserving fermion infrared theorem remains open.
