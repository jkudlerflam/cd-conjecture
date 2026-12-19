# Six leading Majorana crossings at three physical states

**[Proved, computer-assisted.]** A weak uniform
field and a second spin coupling give an extra direction of
intercell propagation in the [mobile wall](../d3_flat_wall_20261219/MOVING.md).
On [the tuned interval](CERTIFICATE.md) the fourth-order spin chain
has **six simple linear modes** counting multiplicity,
three with each sign of velocity. The leading free
charges are $c_L=c_R=3/2$. The endpoints require exact tuning.
There is no claim about the infrared theory at fixed nonzero
hopping.

## Physical bond

Use the three letters $0,1,W$, ordinary Pauli matrices extended
by zero on W, and $P=|W\rangle\langle W|$. Take the same
Hermitian nearest-neighbour bond on every edge, with site
terms split equally,
$$
\begin{aligned}
 H_0 &= \mu N_W+\sum_j [XY+\tfrac34 P Z-\tfrac7{25} Z P]_j ,\\
 V &= \sum_{j,s=0,1} (|sW\rangle\langle Ws|+\mathrm{h.c.})_j ,
   & W_1 &=p\sum_j Z_j+q\sum_j(XX)_j ,\\
 H &= H_0+t(V+W_1)+(-p^2 t^2+g_3t^3+g_4t^4)Y_* ,
   & Y_* &=\sum_j (YX)_j .
\end{aligned}                                                    \tag{1}
$$
In the sum for $V$, $j$ runs over the ring and $s$ over the
two spins. Use $-0.481\le\mu\le-0.477$, $0.0145\le p\le0.016$ and take
$t\downarrow0$ at fixed sufficiently large $L=5J$.
The exact definitions of $q,g_3,g_4$ use
[the finite matrices below](REDUCTION.md). Approximate values
at $p=1/64$ for orientation only are $0.31991703,-3.07918912,17044.294$.

In matrix units before sharing site costs there are four
reversible pairs, four diagonal bond positions and the two
site fields $P,Z$. The $XX,XY,YX$ components share two
double-flip pairs. In this Pauli and wall basis at a single
$t$, the independent inputs allowing both contacts and all
other coefficients to vary are the two contacts, two fields,
one hop, $XX$ and $YX$, fixing $XY$ to one. With the schedule
fixed only $\mu,t$ vary. At small $t$ the ratio of bulk double
flip to wall hop is $(1+O(t^2))/t$, surviving constants and
gradients since both change both letters. There is a more
delicate hierarchy in the separate Pauli coefficients, with
$YX$ of order $t^2/4096$ as $t\to0$ and additional exact
cancellations through order four.

The [static comparison](../d3_flat_wall_20261219/AXIAL.md)
with the [new inputs](static.py) checks every wall spacing
through 500, the remaining tail and the wall-free competitor.
The [two margins](static.txt) exceed $0.00017$. Thus the
bottom $5\cdot2^J$ levels in the fixed-ring limit come from
all translates of repeated W and four spins with one qubit
per cell. No symmetry sector is imposed.

## Fourth-order chain and tuning

In the [ordered Majorana convention](../d3_flat_wall_20261219/AXIAL.md#factorization)
use $L_j=x_2,R_j=x_3$ in gap $j$, with the strings extended
through earlier gaps. The leading spin chain in units of $t^4$
after scalar subtraction has the form
$$
 i\sum_j\left(A L_jR_j+B R_jL_{j+1}+C R_jL_{j+2}
       +D R_jR_{j+1}+F L_jL_{j+1}+H' L_jR_{j+1}\right).           \tag{2}
$$
The ring cut translates the local spin terms, with the usual
parity twist in fermion coordinates. The new coefficient
$H'$ connects the two more distant inactive positions in
a neighbouring pair. The earlier four-crossing bound used
$H'=0$.

First use $g_3$ to cancel the order-three on-cell coefficient.
Compute $B-H'=u+v q^2$ in (2) using its values at $q=0,1$.
Use $q=\sqrt{-u/v}$ and then choose $g_4$ to make $A=C$,
by adding $C-A|_{g_4=0}$ to the coefficient of $Y_*$.
These are definitions by real operations on finite matrices.
Rounding the inputs can spoil lower-order cancellations.

The excitation symbol is twice the Hermitian matrix with
diagonal entries $-2F\sin k,-2D\sin k$ and upper right
$i(A-B e^{-ik}-C e^{-2ik}+H'e^{ik})$.
With $A=C,B=H'$ the upper right becomes
$-2\sin k(H'+C e^{-ik})$. The determinant before doubling is
$$
        4\sin^2 k\,[DF-C^2-(H')^2-2CH'\cos k].                   \tag{3}
$$
At $p=1/64$ [the certificate](CERTIFICATE.md) gives approximately
$C=-40.28,H'=3.495,D=-59.64,F=-28.18$.
The bracket is positive at zero and negative at $\pi$.
Thus both slopes at zero are positive, while at $\pi$
there is one of each sign. The two interior simple zeros
have negative slopes, by differentiating the determinant
and dividing by the trace. This gives three real modes
in each chirality, including the two-dimensional kernels
at zero and $\pi$. The result concerns the common **energy
scale**, with different velocities.

## Checks

Codex GPT-6, 2026-12-19. No independent review.
Run `python3 static.py`, `python3 series.py` and `python3 bounds.py`
here with [the listed dependencies](requirements.txt), about
20 seconds. [Verified signs](bounds.txt).
The [spin calculation](series.py) works in all spin columns
and tests the remainder after removing the six allowed terms.
[Reduction and cancellation proof](REDUCTION.md).

[Physical comparison](PHYSICAL.md) proves period-five wall
order at weak fixed hopping. On compatible invariant ground
limits $S(5\ell)=(1/2+o(1))\log\ell$ for $1\ll\ell\ll1/t$.
It also matches the six-slope thermal coefficient and
centred levels in simultaneous limits.
A [fifth-order tuning](FIFTH.md) on the same YX entry
keeps the entropy coefficient through $\ell\ll t^{-11/10}$.
Away from that tuning the pair at $\pi$ leaves a
logarithmic ground-energy signature and a thermal
crossover to four slopes.
The [fifth coefficient is quadratic](QUADRATIC.md).
[Interval arithmetic](FIFTH_BOUNDS.md) certifies
$g_5^*(1/64)\in(58260,58261)$ and $g_5^*>0$ on the
whole parameter interval. Thus (1) without the extra
tuning has the six-to-four crossover.
The [sixth-order tuning](SIXTH.md) on the same bond
keeps the full coefficient $1/2$ on intervals
$1\ll\ell\ll t^{-11/5}$. With just the fifth tuning
this is guaranteed through $\ell\ll t^{-2}$. The
two logarithms and the actual thermal crossover of
the original bond are given by (13) and (14).
The [sixth-order interval calculation](SIXTH_BOUNDS.md)
gives $-66770950<g_6^*(1/64)<-66770949$ with the
quartic contribution included.
In fact it is [strictly negative](SIXTH_INTERVAL.md)
on the entire tuned interval. Tuning through degree
five alone places the system in the second row of (12).
For $p,q>0$ the [full transverse window](REGION.md)
extends from about 0.0142584 to 0.0168949 in $p$.
At each endpoint the interior pair merges into a cubic
zero. The Wick mass contribution vanishes at exactly
one point in the larger open window.
At the lower boundary the [four slow roots](CUBIC.md)
from the original bond give a [cubic to linear crossover](CUBIC_THERMAL.md)
at physical temperature of order $t^{11/2}$.
The [physical interval entropy](CUBIC_ENTROPY.md) has
logarithmic slopes $1/3,2/3,1/3$ on widening ranges
separated by $t^{-1/2}$ and $t^{-1}$. The proof runs
to $\ell\ll t^{-3/2}$. The intermediate slope alone
does not give an infrared central charge.
On the [slow finite-size scale](CUBIC_TORUS.md) the
bulk-centred spectrum has two oscillator factors and an
explicit shifted charge lattice. Along aligned sequences
its first positive scaling dimension is $1/4$.
