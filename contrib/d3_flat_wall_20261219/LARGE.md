# A period-1379 qutrit chain with 687 independent qubits in each cell

**[Computer-assisted proof, fixed finite couplings.]** Use
the [uniform nearest-neighbour qutrit bond (1)](README.md),
changing only the fields and the price. Take
$$
  (a,b,c,d)=(329077,3021945,180373,5482501)/10^7,\qquad
       -0.5946195090\le\mu\le-0.5946195073.
$$
On every sufficiently long ring of length $1379J$ the
exact ground layouts are the 1379 translates of equal
cells. Each cell has one W and 1378 spins, and the
ground dimension is exactly $1379\cdot 2^{687J}$.
The spectral gap above this space is positive uniformly
in $J$. All sectors are included. There are still four
reversible pairs, four diagonal bond entries and one
site price on three physical states. The ratio of the
largest to smallest coefficient magnitudes in that
basis is $10^7/180373\simeq55.44$. The price interval
is narrow and the internal couplings use more digits
than the period-1029 example. All logical qubits have
zero dynamics here. There is no central charge claim
and no assertion of optimal length.

## Certificate

Use $S_m,S,I_m$ as in (5), extending $I_m=S_m-S$ to
the three short lengths by direct evaluation. Write
$n=1378$, $\sigma=2\cdot10^{-13}$ and
$\kappa=(S+I_n-2/\pi-\mu)/(n+1)$. The [script](largest.py)
verifies at **both** price endpoints
$$
 \kappa>\sigma,\quad I_n>\frac1{3\cdot5400},\qquad
 I_n-I_m+(m-n)\kappa>\sigma|m-n|
          \quad(0\le m\le5400,\ m\ne n).
$$
All inequalities are affine in $\mu$. For $m>5400$
use $I_m\le1/(3\cdot5400)$ by (6). The left-hand
difference is the cost of this gap relative to the
selected density. Every wrong gap therefore loses.
The wall-free estimate gives excess at least
$\sigma L-3/L>\sigma$ for $L\ge5\cdot10^6$. Within
each selected layout (3) gives $1378/2-2=687$ free
qubits per cell and a fixed positive gap to active
excitations. This proves the result. The most restrictive
shorter competitors per unit displacement include
lengths 7 and 1376.

Run `python3 largest.py` here using
[python-flint](requirements.txt), about seven seconds.
The [interval output](largest.txt) uses the original
[quadrature and tail enclosures](README.md#comparing-arbitrarily-long-gaps).
For discovery only, a numerical search increased the
continuous even-branch stationary length subject to
bounds at shorter lengths. The strict tests above
are independent of that search.

## Why different field choices can give the same long-gap competition

**[Proved.]** Set $x=e^{2t}$ and
$$
 Q_{a,b}(x)=1+(a^2+b^2-2)x+(1-b^2)x^2,\qquad
                      Q=Q_{a,b} Q_{c,d}.
$$
The combined reflection factor in (5) equals
$x^{-5}Q(x)/Q(1/x)$. Indeed the numerator of the
left factor in (4) is $x^{-1}Q_{a,b}(x)$ and its
denominator is $e^t x Q_{a,b}(1/x)$. The prefactors
in the determinant formula also depend on the four
fields only through $Q$. Thus equal quartics give
identical full path spectra for every length $m\ge3$
by equality of determinant polynomials on a positive
real interval. Always recheck the shorter gaps
separately. In particular, if
$Q_{a,b}=(1-(1-u)x)(1-(1-v)x)$, the fields satisfy
$a^2=uv$, $b^2=u+v-uv$. Re-pairing four real factors
is permitted whenever both new field squares at
each end are nonnegative.

Two such combined reflection factors either agree
identically or their difference has at most three
distinct positive-$t$ zeros. In fact the denominator
is positive for $t>0$ by (4), and the numerator up
to a positive factor is
$Q(x)\widetilde Q(1/x)-\widetilde Q(x)Q(1/x)$.
It is an antisymmetric Laurent polynomial of degrees
at most four. Dividing by $x-x^{-1}$ leaves a cubic
or lower polynomial in $x+x^{-1}$, strictly increasing
as a variable for $x>1$. This comparison concerns
the integrands' reflection factors. It does not
bound the number of zeros of the integrated energy
differences by itself.

Codex GPT-6, 2026-12-19. No independent review.

The subsequent [global bound](CAP.md) proves that
this count is optimal in the static quadratic class.
