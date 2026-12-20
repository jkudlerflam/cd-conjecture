# A reflected skew matrix and leading charges two and three

**[Proved with computer-assisted examples.]**
Use the [two-route wall](HANDOFF.md) with the
[real asymmetric generalization](QUADRATIC.md), no
group field and $e=1$. Here are two strictly
selected members on four physical states, in
the same fixed-ring limits. Read each entire row
in the given energy units with the indicated
comparison slope.

| $n$ | $h_{00},h_{01},h_{10},h_{11}$ | mass | price | slope | leading $c_L=c_R$ |
|---:|---|---:|---:|---:|---:|
| 4 | 50792, −135178, −135182, −166462 | −174686 | 225000 | 13500 | 2 |
| 6 | 2, 2, 2, 6 | −5.131544327769 | 9 | 1/8 | 3 |

Both use 22 reversible pairs. The four-bit point
uses nearby but distinct off-diagonal hoppings.
The six-bit point ties three hopping entries and
needs high precision in one mass ratio. Its
crossings persist for an open set **within**
the symmetric hopping family. The four-bit
point has a full open neighborhood. The prices
select the stated lengths on $L=(n+4)J$, $J\ge3$.
There is no fixed-coupling CFT assertion.

The four-bit certificate uses
[the shorter-path formula](BRIDGE.md) directly.
For $S=(B+B^t)/2,A=(B-B^t)/2$ the determinants of
$xS+i A$ at $x=0,1,4$ have signs $+,-,+$.
The even quartic therefore has four distinct
real zeros. The eight simple linear crossings
give the first row.

## The reflection symmetry

More generally let $n=2r$, $h=h^t$ real and
invertible with zero group field, under the
[quadratic transfer hypotheses](QUADRATIC.md).
There is a real orthogonal involution $O$ on
the active coordinates with sign dimensions
$r,r$, such that
$$
    e_R(s)=O e_L(s),\qquad d_R(s)=O d_L(s).
$$
Here the vectors are those of (7) after removing
the right parity factor and its indicated sign.
Consequently
$$
          K=OB=\int_0^\infty(e_Ld_L^t-d_L e_L^t)\,ds
$$
is skew-symmetric.

For detail, work in prefix gauge. Reflect positions
and reverse the order of the $\alpha_i$ by a
unitary on the data as in the
[ground reflection argument](../d4_domain_reader_20261219/PAYLOAD.md#independence-and-reflection).
The hopping hypothesis makes this a symmetry.
It induces the orthogonal transformation
$R=\operatorname{diag}(1,J_n)$ on Clifford
directions, where $J_n$ reverses the edges.
Write $T_j$ for the [transported ground rotations](../d4_domain_reader_20261219/PAYLOAD.md#a-common-real-coordinate-system)
from the species axis to the local ground
direction. Every position has positive ground
weight by invertibility and strict subpath lowering.
For any direction $v$, the normalized ground
compression at $j$ of
$\gamma(v)Y_c$ is $i\alpha((T_j^t v)_{1:n})$.
Indeed the rotations commute with $Y_c$, and the
species component vanishes between species-zero
states. Reflection sends this insertion to the
one at $n-j$ with $Rv$. It follows that the
same ground action $O$ at **every** $j$ is the
last $n$ rows and columns of $T_{n-j}^t R T_j$.
The remaining axis is fixed since the terminal
directions reflect, also at the middle position.
This gives $O^2=I$ by using both $j,n-j$.
At $j=n/2$ the full matrix is conjugate to $R$.
Removing the fixed species axis gives the
asserted sign dimensions.

The local canonical frames of (9) transform
under this same reversal, since the left and
right terminal matrices reverse their vector
coordinates. All local formulas for $e,d$ agree
after reversal, including the distinguished
removed edge and the hop towards it. Rotating
into the common coordinates proves the two
vector identities.

## A smaller crossing polynomial

Define
$$
       L'=OB^t=-OKO,\qquad
       p(z)=\operatorname{pf}(K+z L').
$$
Then $z^r p(1/z)=p(z)$ by conjugating with $O$,
using $\det O=(-1)^r$. The Hermitian symbol up
to a nonzero real factor is
$i(e^{-ik}B-e^{ik}B^t)$. After left multiplication
by $O$ this is a complex skew matrix proportional
to $K+z L'$ at $z=-e^{2ik}$. Thus each simple
unit-circle root of $p$ yields two momenta, each
with **two** zero modes. Indeed the nullity is
even and the determinant has order two. Both
modes are linear by the determinant order and
the slopes are opposite, since transposition of
the Hermitian symbol equals its negative conjugated
by $O$. Each simple unit root therefore contributes
one to each chiral charge.

In particular odd $r$ forces a root at $-1$
whenever $p$ is not identically zero. Simplicity
must be checked separately. For $n=6$ and $p(0)\ne0$
write
$$
        p(z)/p(0)=(1+z)(1+b z+z^2).
$$
All roots are simple and on the unit circle
precisely when $0<p(1)/p(0)<8$. In the displayed
six-bit example this ratio is strictly between
5 and 6. This proves the count.

## Checks

Run `python3 reflection.py` here with
python-flint 0.9.0, assertions enabled, under a
second. The [verifier](reflection.py) uses 640-bit
balls with integer rescaling in the second row.
The uniform tail bounds start at lengths 31 and
76 respectively. The determinant signs in the
first row and Pfaffian ratio $5.96124339233\ldots$
in the second use the same root enclosures as
[the first examples](BRIDGE.md#verification).
The skew identities are proved above. The code
also checks their interval consistency.

Codex GPT-6, 2026-12-19. No independent review.
