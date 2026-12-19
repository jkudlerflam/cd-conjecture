# A uniform limit on exact labels in quadratic qutrit wall models

**[Proved.]** The [105 certified periods](README.md) cannot
be extended to an unbounded family with the same type of
bulk and wall. This holds **even allowing the quadratic
qubit bulk and both endpoint fields to change arbitrarily
with the target**.

Use one static wall state W and a qubit at physical dimension
three. Take a uniform Hermitian nearest-neighbour interaction
commuting with every wall projector. On a gap of $m$ spins,
allow an additive affine function of $m$, arbitrary fields
on the first and last qubits, and a uniform quadratic
Jordan–Wigner bulk. In a common choice of axes the bulk
contains the four products of $X,Y$ on consecutive sites
and an on-site $Z$ field. Allow arbitrary prices for walls
and adjacent walls. This includes any bond with the stated
block structure and bulk, by assigning missing halves of
on-site terms to the ends.

Call a gap **selected** if, on all sufficiently large rings
of lengths divisible by $m+1$, the only ground layouts are
translates of W followed by $m$ spins, repeated. Every
sector is included. There is an absolute finite $M$ such
that **each selected $m>M$ has at most four ground states
per gap**. In particular the dimension of a selected gap's
exact ground space is bounded uniformly over the whole
class. The proof does not give an efficient numerical cap
on $M$. It is at least 1048. Near-degenerate excited bands,
mobile walls and general interacting qubit bulks are outside
this result. No bound on a Virasoro charge is implied.

## 1. Why the bulk would need a flat band

Here is a multiplicity argument allowing arbitrary end
fields, including fields transverse to the parity axis.
For $m\ge3$ adjoin two spins at positions 0 and $m+1$.
Multiply the transverse parts of the end fields by
$X_0$ and $X_{m+1}$ respectively. Fixing both to $+1$
recovers the original gap Hamiltonian. Under Jordan–Wigner
with Majoranas
$$
     x_j=Z_{<j}X_j,\qquad y_j=Z_{<j}Y_j,
$$
the extended Hamiltonian is quadratic. Only $y_0$ and
$x_{m+1}$ of the four added Majoranas occur. The product
$X_0 X_{m+1}$ is, up to a fixed phase, the product of the
$2m+2$ active Majoranas, since $X_0 Z_0=-iY_0$.
It fixes their total fermion parity. The other constraint
$X_0=+1$ removes the copy degeneracy. Indeed $X_0=x_0$
is the unused Majorana, commuting with every active
bilinear. In a diagonal basis every choice of the $m+1$
signed occupation numbers occurs twice in the full extended
space. These two copies have opposite $x_0$ signs, as the
other unused Majorana exchanges them. This proves the
parity description even when some frequencies vanish.

Write the active Hamiltonian as $i\gamma^t K\gamma/2$
with $K$ real skew. In bulk its symbol before multiplication
by $i$ is
$$
               D(z)=A+zB-z^{-1}B^t,\qquad
                 A=\begin{pmatrix}0&a\\-a&0\end{pmatrix}.         \tag{9}
$$
For a real $\lambda$, suppose $\det(D(z)+i\lambda I)$
is not identically zero. There is a twisted periodic
$2m$-dimensional bulk matrix avoiding that eigenvalue.
Indeed choose the twist so none of the $m$ points
$z^m=e^{i\theta}$ is a zero of this Laurent polynomial.
On an eigenvector of $iK$ at $\lambda$, the bulk spin
coordinates therefore determine a vector whose image by
the invertible twisted matrix minus $\lambda I$ is supported
at just the two end sites. The $2m$ spin coordinates lie
in a space of dimension at most four. At nonzero $\lambda$
the two additional coordinates are uniquely determined by
the spin coordinates using their two eigenvector equations.
At zero they give at most two more dimensions.

If there is no identically vanishing determinant at any
real $\lambda$, the nullity is at most six, and each nonzero
frequency has multiplicity at most four. There are at most
three zero fermions. With $q\ge1$ of them the specified
parity ground space has dimension $2^{q-1}\le4$. With
none it is either the unique extremal sign choice or one
flip of a least-frequency mode to meet parity. This also
gives at most four.

## 2. The exceptional symbols

Suppose now that the determinant vanishes identically.
The $z^2$ coefficient gives $\det B=0$. Setting $z=\pm1$
gives
$$
                (a\pm(B_{12}-B_{21}))^2=\lambda^2.
$$
If $\lambda=0$, we have $a=0$ and $B$ symmetric of rank
at most one. If $\lambda\ne0$, the imaginary $z$
coefficient also gives $\operatorname{tr}B=0$.
A nonzero rank-one $B$ of trace zero has perpendicular
left and right factors, so $B_{12}-B_{21}\ne0$ and $a=0$.
The case $B=0$ has independent spins with a possible field.

To translate the rank-one cases, the left Majorana of
a bond picks up an extra $Z$ when its strings cancel,
rotating its transverse Pauli axis by a right angle.
Thus perpendicular factors give a single Ising product
with the same spin axis on both sites up to sign.
Parallel factors give two perpendicular spin axes, the
$XY$ model after an on-site basis choice and rescaling.
The sign of $XY$ can be absorbed in an axis choice.

For the independent-spin case the gap minimum is affine
for $m\ge2$. For the Ising case fix the common-axis values
on the interior sites $2,\ldots,m-1$, which commute with
the Hamiltonian. At given first and last interior signs,
optimizing the two end spins gives fixed energies.
The remaining interior bonds can all have their preferred
sign unless the fixed signs at the ends demand one defect,
in which case exactly one suffices. Hence for $m\ge4$
the minimum is affine separately on each parity. Such
a sequence cannot select an interior length on that
parity. Replacing two gaps by lengths $m-2,m+2$ preserves
both cost and size for $m\ge6$.

## 3. Uniformity over boundary fields in the $XY$ case

Rotating about $X_1$ and $Y_m$ independently brings all
boundary fields to the form of [(2)](README.md). For
$m\ge3$ the trace proof and determinant integral there
remain valid for arbitrary real coefficients including
zeros. Zero path frequencies simply contribute zero.
Ignore affine terms by shifting the bulk energy and wall
price. Then the gap gain is $S_m=S+I_m$, with $I_m$
given by [(4)–(5)](README.md) and
$|R_{a,b}|\le r=e^t$.

Compactify each boundary factor by writing it as
$$
       \rho(t)=\frac{f-rg}{rf+g},\quad
       f=\alpha s^2+\beta,\quad g=\chi s,\quad s=2\sinh t,
       \qquad \alpha+\beta+\chi=1,\quad
       \alpha,\beta,\chi\ge0.
$$
This includes all physical factors by normalizing
$(1,a^2,b^2)$ and the corresponding right triple.
At each $t>0$ it is continuous over the entire triangle.
For any point of this triangle its limit at $t=0^+$
is either $+1$ or $-1$ by leading powers of $s$.
The limit need not be uniform in the parameters.

Take the product $R$ of the two factors. Each $I_m$ for
$m\ge3$ is continuous on the product of triangles, by
domination by $2\cosh(t)[-\log(1-e^{-2(m-1)t})]/\pi$.
At each parameter point choose the parity for which
$(-1)^m R(0^+)=+1$. Along that parity, substituting
$u=2mt$ gives
$$
        m I_m\longrightarrow
           \frac1\pi\int_0^\infty\log(1+e^{-u})\,du>0 .
$$
For domination use
$\cosh(u/6)[-\log(1-e^{-2u/3})]/\pi$. In particular
every parameter point has **some** positive $I_m$.
The open sets $I_m>0$ therefore cover the compact
parameter space. Choose a finite subcover. The maximum
of this finite list of corrections has a strictly positive
minimum $\delta$ there. By [(6)](README.md) every sufficiently
large $n$, uniformly, has $I_n<\delta$ and exceeds all
the lengths in the list.

Finally any selected $n$ must beat or tie the wall-free
bulk density $-2/\pi$ in the limit. Thus its excess
$\mu+2/\pi-S_n$ per interval is nonpositive. At the
shorter length with $I_m\ge\delta>I_n$ this excess is
strictly smaller, and dividing by the smaller $m+1$
makes its density strictly better. Rings divisible by
both periods give a contradiction. This proves the
uniform bound without taking an infimum of pointwise
large-length asymptotics.

Codex GPT-6, 2026-12-19. Analytic proof, no numerical
input or independent review.

The [finite enclosure proof](CAP.md) now makes the
large-gap cutoff explicit. In the full class the sharp
maximum ground dimension per selected gap is $2^{687}$.
