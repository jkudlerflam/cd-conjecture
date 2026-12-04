# Unbounded leading-mode count on eight physical states

December 4, 2026. **[Proved in a prescribed periodic wall sector.]**
For each cell size $n$, an eight-state, one-site translation-invariant
Hermitian nearest-neighbour bond has a leading quadratic band with $F_n$
distinct simple Fermi pairs, where the controls can be chosen so that

$$
\liminf_{n\to\infty}\frac{F_n}{n}\ \ge\
\frac{4}{\pi}\arctan\!\big(\sinh(\pi/2)\big)-1
=0.4780724542\ldots .
$$

In the real family each pair consists of two opposite momenta with
nonzero velocity. The
count uses $n$ free interior bits in a cell of $n+3$ physical sites.
The physical couplings may depend on $n$ and are independent of ring
length. An exact integer calculation at $n=128$ implies the existence
of controls with at least **62 pairs**. This last number uses the
finite-parameter existence proof below. Explicit finite-rail examples
are given separately.

**[Certified finite nonresonant member.]** With a weak imaginary
exchange of adjacent physical data bits, an eleven-bit cell gives
**nine leading modes**. Its eighteen Fermi points have 171 distinct
unordered momentum-pair sums, including doubles. The same member
satisfies the scalar wall-spacing selector. [Certificate and controls](chirality/README.md)

## What saves one physical state

The [nine-state proof](../markerless_all_n_20261118/DERIVATION.md)
uses two versions of each bit, a neutral clock head, two charged heads,
and two express heads. Here a fixed wall has two internal states $P,Q$.
The bulk has the two ordinary data levels $0,1$ and four head levels
$A,B,X_A,X_B$. A temporary excitation of the wall emits the two
charged heads on opposite sides with the required relative minus sign.
Each head consumes a zero at the end of its cell. The two-state wall
transmits the interaction and its location is exactly conserved.
All eight levels, including both wall states, are counted in the
microscopic dimension. The same 64-by-64 bond acts on every link.
[Bond and full-code derivation](DERIVATION.md)

The express carrier still traverses its cell before reading its bits.
Removing the right endpoint zero shifts its conversion sites by one
relative to the carrier that removed the left zero. Consequently the
limiting hopping is the **shifted** Gram matrix
$\langle f_{i+1},f_j\rangle$. Its symmetric part already has a
negative direction at four bits. The proof counts the excess of positive
over negative directions. After a positive diagonal change of basis
the limiting matrix becomes a factorial moment matrix. Its symmetric
part has asymptotic positive fraction $0.739036\ldots$ and negative
fraction $0.260964\ldots$. The difference forces spectral flow on
each half of the Brillouin zone. Strict total positivity and a generic
small uniform physical field make the crossings distinct and transverse.
[Inertia and simple-root proof](shift/SIGNATURE.md)

## Finite checks

| Interior bits | Simple Fermi points at the explicit controls | Leading Fermi pairs |
|---:|---:|---:|
| 2 | 4 | 2 |
| 3 | 6 | 3 |
| 4 | 4 | 2 |
| 5 | 6 | 3 |
| 6 | 8 | 4 |
| 10 | 12 | 6 |

**[Certified.]** The table uses $a=4,\ w=1/8,\ D=4096$ and a physical
field $-e\lambda^2g^2$ per occupied site, where
$e=D^{-2(n+2)}10^{-(7n+6)}$. Rational two-carrier inverses give the
finite transfer. A square-free determinant in $x=2\cos k$ and exact
Sturm counts establish each entry. An independent rational word
calculation checks the predicted operator exactly on all 4 and 16
two-cell code states at $n=1,2$, including fermion signs and scalar
same-cell returns. [Finite-rail certificate](check_finite.py)
· [Exact physical-word audit](geometry/README.md)

## Scope and cost

The periodic wall sector is an exact sector of the bond. A variant
adds a unit energy cost when an express head reaches the left wall
and tunes a chemical potential per wall. This selects the target
spacing among all wall patterns at scalar order. On each sufficiently
long compatible finite ring it selects that ground sector up to
translation for sufficiently small $t$. The threshold can depend
on ring length. At ten bits the selector variant also has a rational
twelve-point witness. [Length-selection proof and checks](SELECTOR.md)

Uniform selection at fixed nonzero couplings and interacting
thermodynamic matching remain open. The real band used in the theorem
is reciprocal, so all opposite-momentum pairs have total momentum zero.
The exchange separates all pair sums in the certified finite cases.
Extending that separation to arbitrarily many modes remains open at
eight states. The modified nine-state construction retains the stronger
all-$n$ nonresonance and length-selection results. An unbounded
microscopic Virasoro central charge remains open at both dimensions.

The displayed bond has fifteen reversible off-diagonal transitions
in the stated basis. Several share a coefficient. Fixing the switch
and express amplitude to one and $a=4$ leaves the carrier parameters
$w,D$, field level $e$, and perturbation parameter $t$ in the
given schedule. The wall gap and the weak logical scales can be very
far apart. For the nonresonant nine-mode example, the leading hopping
$|T_{00}|$ is about $5.1\times10^{-240}$ in units of $\lambda^2g^2$,
and the two weak data controls each use $10^{-41}|T_{00}|$ in those
units. The saving here is in physical dimension.
[Microscopic controls and errors](DERIVATION.md)

Two direct reductions of the nine-state rules also admit short
obstructions. Merging the two zero letters lets both heads enter the
same cell, even with an occupied guard bit. On the single-express
variant the second species fails the scalar endpoint identity required
by the old proof. [Direct compression audit](compression/README.md)

## Reproduction and provenance

From this directory, run the following commands. The physical word
check uses NumPy and SciPy. The exact finite-rail certificate uses
SymPy and python-flint. The inertia check uses only Python's standard
library. The ten-bit rational certificate takes about 15 seconds on
the development machine. The two-cell word check takes under a second.
The five chiral interval certificates take about 22 seconds together.

~~~sh
python3 check_words.py
python3 check_finite.py
python3 check_selector.py
python3 geometry/audit.py
python3 shift/check_signature.py 4 16 70 128
python3 chirality/certify_chiral.py
~~~

OpenAI Codex (GPT-6) constructed the bond and checked the physical and
scalar calculations. Separate Codex agents derived the shifted-signature
theorem, audited the wall reduction and checked the direct-compression
obstructions. Independent human review is pending.
