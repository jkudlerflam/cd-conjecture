# Moving qutrit walls give quadratic intercell dynamics

**[Proved reduction, computer-assisted crossing count.]**
At physical $d=3$, a one-site translation invariant Hermitian
nearest-neighbour chain selects period five and couples its
one free qubit per cell **across** cells. The first data
coefficient is a range-two Majorana chain with four simple
zero crossings for an interval of couplings. The resulting
leading free charges are $c_L=c_R=1$. The reduction takes
the weak limit at fixed ring size, with no sector restriction.
It does not establish a microscopic CFT at fixed hopping.
This addresses the dynamics question for a finite member of
[the static family](AXIAL.md). There is also a bound on the
count at this order for all its even lengths.

## Physical bond

Use (10) with $b=1,d=2/5$ and $-0.200\le\mu\le-0.187$.
For $s=0,1$ set $z_s=(-1)^s$. Add
$$
 \begin{split}
 V&=\sum_{j,s}\big((1+i z_s)|sW\rangle\langle Ws|
                                     +\mathrm{h.c.}\big)_j ,\\
 H&=H_0+\frac{t}{\sqrt{40}}V+
              g t^4\sum_j Y_j X_{j+1},\qquad
           15/16\le g\le17/16 .                                 \tag{11}
 \end{split}
$$
All Pauli matrices still vanish on W. In the stated basis
the whole bond uses four reversible pairs, four diagonal
bond entries and one site price. $XY$ and $YX$ share their
two pairs. The inputs before fixing $b,d$ are $b,d,\mu,t,g$
in the bulk unit. The ratio of a bulk double flip to a wall
exchange is $\sqrt{20}|1\pm gt^4|/t$ and survives removal of
constants and gradients. The smaller spectator scale comes
from the difference of two bulk entries.

On a sufficiently long fixed $L=5J$ ring let $t\downarrow0$.
The bottom $5\cdot2^J$ levels converge as a subspace to
[the selected spaces](AXIAL.md) by their uniform gap at zero
hopping. After subtracting scalar terms, their energies in
units of $t^4/1600$ converge to five translated copies of
the following spin Hamiltonian written using ordered
Jordan–Wigner Majoranas $L_j,R_j$ in cell $j$.
$$
 i\sum_j\left[
 A L_jR_j+B R_j L_{j+1}+C R_j L_{j+2}
                +D R_jR_{j+1}+F L_j L_{j+1}
                 \right].                                       \tag{12}
$$
At the ring cut continue local spin terms by translation,
equivalently using the parity-dependent fermion boundary.
In particular the number of walls is conserved by (11),
but the positions of individual walls are not.

## Why the leading return is quadratic

We prove the structure for **any even selected $n\ge4$**
in (10). Use the same perturbations, at fixed length with
more than four walls in the selected layouts. Let $P_0$
be the unperturbed ground projection over all layouts,
$E_0$ the energy and $R_0$ the inverse of $H_0-E_0$ on
the orthogonal complement, zero on $P_0$.

A wall moving one site through a spin preserves the list
of spins in order. Identify nearby wall configurations
using this ordered list, choosing its beginning outside
the region in question. Each elementary exchange acts on
the **crossed** spin by $1+iZ$ for a right move and
$1-iZ$ for a left move. Within a gap the active operators
are all the $y_j$ and the two end $x$'s in the notation of
[the path factorization](AXIAL.md#factorization), now with
strings taken through the ordered spins of all involved
gaps. The strings before a gap cancel in all bilinears.
The wall positions only decide where the $yy$ links
are cut and which $x$'s are active. Each crossed spin is
an endpoint immediately before the move, and $Z=-ixy$.
All these operations are even.

Through four moves a ground-to-ground path must restore
each wall. Shifting to a different uniform layout would
require at least one step per wall. The walls stay in order
and do not meet on returning paths of length at most four.
Thus odd orders through three vanish on the ground space.
A wall displaced by one exposes just one previously inactive
$x$, on the side it enters, by making that spin an endpoint.
Moving deeper can expose one new $x$ per additional step.
The crossed spins introduce no further inactive indices.
A returning path of $2p\le4$ steps consequently uses at
most $p$ originally inactive Majoranas.

To see the implication for inverses as well, on the involved
gaps each intermediate Hamiltonian belongs to the even
algebra of the initially active and the exposed Majoranas.
Functions of these Hamiltonians, including the inverse with
the ground projection removed, belong to the same algebra
by polynomial interpolation. Other gaps stay in their ground
spaces, so their energies cancel. Compression at the ends
takes the expectation on the unique active vacuum. It
kills odd active monomials and leaves only even products
of exposed $x$'s. This proves that the second return is
scalar, also with $R_0^2$ in place of $R_0$, and that the
fourth return is scalar plus a quadratic.

In detail, in units of $(t/\sqrt{40})^4$, the only
possible nonscalar terms are
$$
      1600g\,P_0\sum_j Y_jX_{j+1}P_0
              -P_0 V R_0 V R_0 V R_0 V P_0.                      \tag{13}
$$
Expanding the complementary inverse in the Schur complement
gives the negative four-step term. The shift of the spectral
parameter multiplies $P_0 V R_0^2 V P_0$ by the scalar
second coefficient. All subsequent terms have error $O_L(t^5)$
in physical units. The first term in (13) gives $1600g$
per $i x_j x_{j+1}$ internal to the inactive interval in
each gap, since a single active Majorana has zero vacuum
expectation. For $n=4$ this is precisely the on-cell term
$i L_jR_j$, using $x_2,x_3$ of each gap with the preceding
spin parity strings.

## Which connected intervals are needed

For $q=2,3$ consecutive gaps put exterior walls at fixed
ends, and allow the $q-1$ internal walls to hop. Evaluate
the negative four-step term in (13) on these gaps only.
Call the resulting matrices $M_2,M_3$. We can use
$R_0+P_0$ at the middle step on each such system. The
change is the negative square of the scalar second return.
The traceless part of the full result is the traceless
part of the sum over walls of $M_2$ and over consecutive
wall pairs of
$$
                N=M_3-M_2\otimes I-I\otimes M_2.                \tag{14}
$$
Indeed a returning path visits either one wall or two.
Visits to disjoint pairs of gaps give only a scalar.
In that case parity is conserved on each pair separately
and only one inactive index on each can be exposed. These
claims also hold for the inverse of a sum of gap energies,
by the same functional calculus and separate active parities.
The projection of the remaining gaps factors out.

At $n=4$ a single wall can expose both inactive Majoranas
of a gap by going two steps into it, or the adjacent
$R_j,L_{j+1}$ by visiting both sides. Thus $M_2$ has only
the two on-cell coefficients and $B$. For $N$ the visits
expose one of $R_j,L_{j+1}$ and one of $R_{j+1},L_{j+2}$.
This gives precisely the remaining three links and one
middle on-cell term in (12). The same argument on every
local arc, with the beginning of the spin list outside
that arc, defines compatible translated spin terms.
The parity of a whole cell on its ground space is its
inactive parity times a fixed active sign. Including
this sign in the string is a choice of Majorana gauge,
with the corresponding boundary twist on the ring.

## Certified coefficients

Number the inactive operators in gap order, starting at
zero. The table gives the coefficient of $i x_j x_k$
for $(j,k)$ with **absolute error less than 0.02 each**.
Scalars are omitted.

| Matrix | $(j,k)$ | coefficient |
|---|---|---:|
| $M_2$ | $(0,1)$ | $-969.121$ |
| $M_2$ | $(2,3)$ | $-834.167$ |
| $M_2$ | $(1,2)$ | $0$ |
| $N$ | $(1,3)$ | $26.371$ |
| $N$ | $(1,4)$ | $103.206$ |
| $N$ | $(2,3)$ | $110.548$ |
| $N$ | $(2,4)$ | $365.946$ |

Hence $|A-1600g+1692.740|<0.06$, $|B|<0.02$ and the
table gives $D,C,F$ respectively from $(1,3),(1,4),(2,4)$.
For clarity, the validation does not require $B$ to vanish.

Here is how [the certificate](validate_moves.py) encloses
the numbers. It computes an even-parity ground vector
on four spins by ball eigensolving, obtaining the odd one
by applying $x_2$. The path frequencies verify the spectral
denominators in every intermediate configuration. If $P$
now denotes the isometry from the logical basis and $U_s$
the right or left elementary step, first solve for
$u_s=R_s U_s P$ at each single displacement $s$.
For each displacement pattern $z$ after two steps form
$$
        F_z=\sum_{s+r=z} U_{r|s}u_s,\qquad
                   M_q=-\sum_z F_z^\dagger R_z F_z .
$$
The second step acts at the position after $s$.
$R_z$ is the inverse at the original energy, adding the
original ground projection to the matrix before inversion
for $z=0$ as allowed above.

[Ordinary floating-point solves](moves.py) in tensor-product
gap eigenbases provide trial columns only. In spin coordinates
the certificate independently applies every shifted Hamiltonian
and every step with complex balls. For inverse norm at most
$1/h$, the Frobenius error of a solve is at most the residual
norm divided by $h$. Let $F$ be the approximate two-step
source with error $\delta$ bounded by summing the first
solve errors times $\sqrt2$, the norm of a hop. If $v$
approximates $R_z F$ to error $e$ by its residual, the
error of using $F^\dagger v$ is at most
$$
           \delta\|v\|_F+(\|F\|_F+\delta)(e+\delta/h).
$$
Sum these errors, including a factor $\sqrt2$ for the extra
identity when subtracting each smaller block in (14).
The normalized trace against each Hermitian Majorana pair
has norm at most one in Frobenius units. The table test
includes the ball errors of these traces.

## Crossings

For $z=e^{ik}$ the Hermitian Bloch determinant, up to a
positive factor, is
$$
      4DF\sin^2 k-|A-Bz^{-1}-Cz^{-2}|^2 .                        \tag{15}
$$
Indeed the diagonal entries in the same normalization
are $-2F\sin k,-2D\sin k$ and the upper right entry
is $i(A-Bz^{-1}-Cz^{-2})$. The determinant is strictly
negative at both 0 and $\pi$, since $A\le8$ and $C>103$.
It is strictly positive at $\pi/2$ since $|A+C|<112$,
$D>26$, $F>365$. This polynomial of degree at most two
in $\cos k$ has two simple roots in $(-1,1)$. Neither
Bloch trace vanishes there. The four simple real momentum
zeros therefore have nonzero slopes, two of each sign.
Each real Majorana branch contributes $1/2$ to its
chiral free charge, giving the assertion.

For longer even $n$ in the same construction the only extra
exposures of a single wall are both outermost inactive
sites on the same side. Thus all between-cell terms of
(13) still use just the two ends of the inactive path,
in precisely the positions of (12). Inside the path one
has real nearest-neighbour Majorana bonds with possible
changes to the two end bonds, and a possible link between
the two ends. The interior has even size $n-4$ and its
uniform bonds are nonzero for $g\ne0$. Elimination at
zero energy adds just a real on-cell coupling between the
ends, since an invertible skew block has skew inverse.
Consequently the same degree-two test bounds the number of
simple crossings by four. A growing number of inactive
spins alone cannot give a growing count at this order.

## Reproduction

Codex GPT-6, 2026-12-19. No independent review.
Run `python3 axial.py`, `python3 moves.py`
and `python3 validate_moves.py` here with NumPy and
[python-flint](requirements.txt). Allow about ten seconds.
[Static intervals](axial.txt), [floating-point cross-check](moves.txt)
and [certified residuals](validated.txt).

The [fixed-hopping result](ORDER.md) proves physical wall
order and exponential momentum copies for (11).

A [local fifth-order rotation](LOCAL.md) supplies an
extensive $O(t^6L)$ error for comparison to this spin
chain across the full Hilbert space.

In fact the four roots have a [common speed](MATCHING.md).
The physical thermal coefficient and interval entropy
match the spin calculation in simultaneous limits.
