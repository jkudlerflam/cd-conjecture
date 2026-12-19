# Relative tolerances of the three four-state examples

**[Computer-assisted proof, leading free bands.]**
Independently multiply every nonzero entry of
$h_{00},h_{01},h_{10},h_{11},m,F,\mu$ in
[the table and the eight-bit extension](README.md) by
$1+y_i,\ |y_i|\le r$. Keep both occurrences of each
walk parameter tied as prescribed. Keep the high tests,
source, Bell state, $e$, absence of field when $F=0$,
and order of limits fixed. For all such changes through
the guaranteed radius the same length wins and the same
count of simple real slopes survives. At the indicated
larger radius one explicit change keeps the spacing
and lowers the number of simple crossings.

| bits | original leading $c_L=c_R$ | guaranteed $r$ | failing $r$ | leading $c_L=c_R$ there |
|---:|---:|---:|---:|---:|
| 4 | 2 | $9\,10^{-6}$ | $1.03\,10^{-5}$ | 1 |
| 6 | 3 | $2\,10^{-12}$ | $2.10\,10^{-12}$ | 1 |
| 8 | 4 | $2\,10^{-21}$ | $2.12\,10^{-21}$ | 2 |

These are **worst-case relative boxes at the stated
centers**. They give no upper bound on what other centers,
coordinates or correlated changes might achieve. In
particular, the decrease in robustness across this list
is not a general scaling law. The eight-bit witness
is very finely tuned even within this restricted family.
The bounds do not control arbitrary perturbations of
the high constraints or any finite-coupling CFT.

## Spacing and spectral bounds

Let $M=\max |h_{ij}|$ at the center. For the chosen
length, divide the price-free path by $M$ throughout
this proof. The [verifier](radii.py) checks a gap
greater than $1/10$ between its two lowest distinct
energies, left terminal species-zero weight $q>1/200$,
and
$$
       (2\|h\|_F+|m|+n|F|)/M<6.
$$
The first two bounds use the central polynomial brackets.
The last inequality controls any direction of relative
changes of norm at most one in the maximum norm.
Neither the determinant of $h$ nor the ground weight
can hit zero in the small real boxes. For the determinant,
the two products in it are opposite in sign in each of
the three tables. The weight bound follows also from
the projector estimate below.

For spacing use an enlarged radius $\eta=2\,10^{-5}$
at $n=4$ and $10^{-6}$ otherwise. At length $k$ the
unscaled energy including price changes by at most
$\eta(6M+k|F|+\mu)$ by the row estimate. The chosen
length uses the sharper $\eta(6M+\mu)$.
The script repeats the [competing-length checks](README.md#terminal-polynomials)
against the slope line with these errors added on the
unfavorable sides. The tail uses the strict norm bound
and $s>(1+\eta)|F|$. Thus the spacing comparison,
including the uniform sectors, survives everywhere needed.

## Analytic signals and a uniform complex bound

Use the unnormalized matrix
$\mathcal B=M q^2 B$ with the *varying* weight $q$ and
the original walk energy units for $B$. Its real sign
tests agree with those of $B$. For real input directions
$u$ of maximum norm at most one put $y=z u$ with complex
$z$. On $|z|\le R_0=10^{-3}$ every entry of $\mathcal B$
has a holomorphic extension of modulus at most 100.
We detail this bound to avoid depending on interval
root stability at the full box radius.

In normalized units write $K(z)$ for the chosen path,
$P(z)$ for its lowest cluster projection by the circle
of radius $1/20$ around the central ground energy.
The perturbation norm is at most $6|z|$.
The resolvent series gives
$$
 d=\|P(z)-P(0)\|\le\frac{120|z|}{1-120|z|}.
$$
In particular at either enlarged real radius $d<1/200$.
At small real $z$ the cluster remains a single energy
by the Clifford multiplicity and the strict central gap.
The analytic normalized trace $E(z)$ on the cluster
therefore satisfies $(K(z)-E(z))P(z)=0$ throughout the
disk by analytic continuation. The resolvent bound
around the original Hermitian spectrum gives
$|E(z)-E(0)|\le6|z|$. Write
$$
   T=(K(z)-E(z))\otimes I+I\otimes(K(z)-E(z))
                                  +\tfrac1{10}P(z)\otimes P(z).
$$
At zero $\|T^{-1}\|\le10$. Its change **before** inversion
is at most $24|z|+(2d+d^2)/10<1/15$. Consequently
$\|T^{-1}\|\le30$ and both $P$ and $Q=I-P$ have norm
at most $25/22$ on this disk. The same estimates hold
for a small enlargement by strict margins.

To see the entry extension, take the two terminal
matrix elements in [the direct power check](README.md#direct-power-check)
with the ground projection on both sides of each,
using $P(z)$ itself on both sides. Replace the product
of the two excited projections and the gap denominator
by $T^{-1}(Q\otimes Q)$. On real inputs this is exactly
the inverse gap pairing by spectral decomposition.
The remaining terminal projections, Pauli factors and
species-zero inclusions have norm one. Each entry takes
the product of two normalized traces with the indicated
Majorana tests, equivalently a single normalized trace
on the tensor product. The two weight denominators
are absent and the normalized energy units supply $M$.
Thus the modulus is bounded by $30(25/22)^6<100$.
In particular this bound needs no assumptions about
excited-level separations inside the complex disk.

## Rigorous perturbation envelopes

For a scalar signal $g$ bounded by $U$ on each such
directional disk of radius $R$, its Taylor tail past
total degree $p$ at maximum coordinate $r<R$ is at most
$$
                T(U,r,R,p)=U(r/R)^{p+1}/(1-r/R).
$$
This is the ordinary one-variable Cauchy estimate on the
ray. All functions used here are analytic in the real
parameters near zero by the same matrix inversions.

For a multi-index $a$ of total degree $k\le p$, $k>0$,
evaluate the coefficient of $y^a$ by
$$
   \frac{1}{a!\delta^k}
       \sum_{0\le b\le a}(-1)^{k-|b|}{a\choose b} g(\delta b),
                \qquad \delta=10^{-38}.
$$
This is exact through degree $k$, by multiplying the
ordinary forward differences. The error is at most
$2^k T(U,k\delta,R,k)/(a!\delta^k)$ because all nodes
have maximum coordinate at most $k\delta$. All samples
are enclosed using the verified transfer code at integer
walks scaled by $2/\delta$, followed by undoing that
energy scaling. The price does not enter the transfer.

First apply this procedure to each entry of $\mathcal B$
with $U=100,R=R_0$. Sum absolute bounds at each degree
for each entry and take the maximum over entries.
This bounds the change by $b$ on a smaller complex
directional disk of radius $R_1$, by evaluating the
positive polynomial at $R_1$ and adding the Taylor tail.
Use the following degree and radius parameters.

| $n$ | $p$ | $R_1$ | grid size |
|---:|---:|---:|---:|
| 4 | 9 | $10^{-18/4}$ | 2002 |
| 6 | 4 | $10^{-24/4}$ | 126 |
| 8 | 3 | $10^{-27/4}$ | 84 |

Now at each sign point $t$ use
$L=(t\,\operatorname{sym}\mathcal B+i\,\operatorname{skew}\mathcal B)/(1+t)$.
Every entry changes by at most $b$ on the smaller disk.
Let $e_j$ be the absolute coefficient of $x^j$ in the
characteristic polynomial of $L(0)^2$. The sum of
squared moduli of all order $n-j$ minors of the Hermitian
center $L(0)$ is $e_j$ by Cauchy–Binet on $L(0)^\dagger L(0)$.
Expanding the determinant by the chosen perturbation
rows and columns, and applying Cauchy–Schwarz to the
center minors, gives the complex bound
$$
           |\det L|\le U_1=\sum_{j=0}^n
                    j! {n\choose j}\sqrt{e_j}\ b^j .
$$
Apply the forward differences again, this time to the
sampled determinants with $U_1,R_1$. Sum the absolute
nonconstant coefficients times $r^k$ with their errors,
and add $T(U_1,r,R_1,p)$. The ratios of these bounds
to the absolute central determinants are all strictly
below one in [the output](radii.txt). Thus the signs
persist on the full box. For $n=6$ the sign grid uses
$33/20$ in place of 2, increasing the margin. All other
grids are unchanged.

## Nearby failures

At each failing radius use $y=r$ times the following
directions, in order of the four walk entries, mass
and field if present. The price is unchanged.
$$
    (-,-,+,+,+),\qquad (+,-,+,-,+),\qquad (-,-,+,+,-,-).
$$
Recompute the transfer directly at these rational inputs.
Interpolate the real determinant of $tS+iA$ as a
polynomial of $t^2$, dividing by $|\det B|$.
Both leading and constant coefficients exclude zero.
At four bits the quadratic has roots of opposite sign.
At six and eight bits the cubic and quartic discriminants
are negative, by the Sylvester determinant formula.
Each therefore has exactly one nonreal conjugate pair.
The remaining roots are simple and positive by the signs
at $t=0,1$ for six bits and $0,1/2,1$ for eight.
Each positive root in $t^2$ gives two real slopes of
each sign, yielding the last column of the table.

Codex GPT-6, 2026-12-19. No independent review.
Run `python3 radii.py` here with [python-flint](requirements.txt)
in about twelve seconds. The script uses 2700-bit Arb
enclosures and exact integer and rational comparisons.
Displayed decimals summarize the bounded quantities.
