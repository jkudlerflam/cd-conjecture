# What a species mass does to the four-state walk

**[Proved.]** Take the [real asymmetric walk](README.md#exact-model-and-payload)
on $n\ge2$ bits, with uniform species mass $m$, arbitrary
scalar potentials at the path vertices and real invertible
hop $h$. Assume $h$ is neither monomial (one nonzero entry
per row and column) nor a scalar times an orthogonal matrix.
Assume the lowest terminal root is simple and the left
species-zero ground weight is positive. Excited roots may
coincide. In the [common data coordinates](../d4_domain_reader_20261219/PAYLOAD.md#a-common-real-coordinate-system),
each terminal heat vector spans exactly
$$
       \dim\operatorname{span}_{s>0} f_j(s)
                    = n-\mathbf 1_{\{m=0\}},\qquad j=0,n.
$$
At zero mass the missing line is **the same at both ends**.
This last conclusion, allowing more missing directions,
even holds with an arbitrary invertible real hop on each
edge.

For the one-site invariant nearest-neighbor $d=4$ model,
take the usual spacing and projection hypotheses at even
$n$ and $U\to\infty$ followed by $\lambda\downarrow0$ on
fixed compatible rings. At $m=0$ every leading transfer
of the form $\int w(s) f_n(s) f_0(s)^t\,ds$ has a common
left and right null vector. This gives a flat zero Majorana
at every momentum. It applies to both signs of the second
wall contribution and every group field, including a field
that breaks reflection. We treat an additional exterior
term separately below. Full endpoint span for $m\ne0$
alone does not establish crossings.

## Exact terminal ranks

Use the [terminal recurrence](README.md#terminal-polynomials).
Write $h=\left(\begin{smallmatrix}u&v\\w&r\end{smallmatrix}\right)$ in row order and put
$$
 A=(A_z,A_x)=((u^2+w^2-v^2-r^2)/2,uv+wr),\quad
 B=(B_z,B_x)=((u^2+v^2-w^2-r^2)/2,uw+vr).
$$
These give the traceless parts of $h^t h,hh^t$ in the
$Z,X$ plane. They have equal nonzero length, and at
least one of $A_x,B_x$ is nonzero. Indeed two diagonal
Gram matrices with distinct eigenvalues force monomial
$h$.

The dimension sought is the rank of the terminal vector
polynomials $(b_n,V_1,\ldots,V_n)$ minus one, numbering
the initial position zero. To see this, the common
denominator $D$ and proper resolvent expansion show that
the coefficient span is the span of the vector residues.
Even at a multiple zero of $D$, self-adjointness permits
only a simple resolvent pole. The ground projection
rotates and then deletes the nonzero ground direction in
this span. The remaining distinct exponential functions
are independent.

Write $\delta=\det h$, $e=uw+vr$, $f=uw-vr$ and
$d=(u^2-v^2-w^2+r^2)/2$. Then
$$
 V_i=\delta^{n-i}(e a_{i-1}+f b_{i-1}),\qquad
 b_i=mD_{i-1}+B_z a_{i-1}+d b_{i-1}.
$$
Here $D_i,a_i$ are monic of degrees $2i+2,2i+1$.
For $m\ne0$, $b_i$ has degree $2i$ including $b_0=m$.
The edge degrees are $2i-1$ for $e\ne0$, and $2i-2$
otherwise since $e=f=0$ would force a monomial hop.
Together with $b_n$ they give rank $n+1$.

For $m=0$ start with $b_0=0$. When $e\ne0$ the edge
degrees still give $n$ independent rows. Successively
eliminating $a_{i-1}$ expresses $b_n$ as their linear
combination. When $e=0$, $B_z f\ne0$. Now $V_1=0$,
the other edge degrees are $2i-3$ and $b_n$ has degree
$2n-1$, again giving rank $n$. Transpose $h$ and reverse
the sites for the other end.

## Why the null lines agree

Write $\gamma(s)=s_0 Z_c+\sum_i s_i\Gamma_i$.
At position $j$ look for a conserved involution
$$
                    C_j=iY_c\gamma(s^{(j)}).
$$
Choose the initial vector on the unit sphere as follows.
For each edge $j$ take the real polar decomposition
$h_j=O_j P_j$ and represent its factors on $Z_c,\Gamma_j$.
First define the update on the entire vector space,
$$
 \gamma(s^{(j)})=\det(O_j)\,O_j\gamma(s^{(j-1)})O_j^t .
$$
This is an orthogonal linear map. It fixes all axes
outside that plane and acts within it by conjugation
times $\det O_j$. Impose one homogeneous linear condition
per edge on the initial vector. The incoming plane
components at $j$ must be perpendicular to the traceless
part of $h_j^t h_j$. These $n$ conditions on $n+1$
unknowns admit a unit solution.

The same perpendicularity holds for $P_j$ by the positive
square root. Thus $C_{j-1}$ commutes with the represented
$P_j$ by two anticommutations. Conjugating $Y_c$ by $O_j$
multiplies it by $\det O_j$. Consequently
$C_j E_j=E_j C_{j-1}$ for the forward hop $E_j$. The
position-diagonal $C$ commutes with the entire zero-mass
walk $K$ and every position projector. It anticommutes
with $Y_c$.

At the left end $C_0$ commutes with the ground residue,
forcing $s^{(0)}$ perpendicular to its vector direction.
In the ground frame $C$ therefore reduces to $\alpha(d_*)$
for a unit $n$-vector $d_*$, since the rotations commute
with $Y_c$ and $iY_c\Gamma_i$ restricts to $\alpha_i$ on
species zero. The [two heat operators](../d4_domain_reader_20261219/PAYLOAD.md#a-common-real-coordinate-system)
using the auxiliary $Y_c$ at either end anticommute with
$C$ on the ground space. Their forms $i\alpha(f_j(s))$
give $d_*^t f_j(s)=0$ for every $s$ at both ends. This
argument also explains why the right physical turn's
additional parity factor should be removed before testing
the common direction.

## Effect of the exterior bits

Return to uniform $h$ and use the axes $A,B$ above.
Set $t_j=A_x^{n-j}B_x^{j-1}$ with zeroth powers one.
An unnormalized solution of the transport equations
has initial coordinates
$$
      s^{(0)}=(-t_1 A_x,t_1 A_z,\ldots,t_n A_z).
$$
Indeed edge $j$ takes $t_j(-A_x,A_z)$ to
$t_j(-B_x,B_z)$ in its plane. Conjugation sends $A$ to
$B$ and has plane determinant $\det O_j$, giving the
stated sign on the perpendicular by the update formula.
Consecutive scalar coordinates agree by construction.
This vector is nonzero even when one of $A_x,B_x$ vanishes.

Use $d_*$ of the same norm $N=\|s^{(0)}\|$ in the ground
frame. At every position the rotated coordinates of
$(0,d_*)$ equal $s^{(j)}$. Indeed $C_j$ intertwines the
ground amplitude there with $\alpha(d_*)$. The amplitude
is a positive multiple of a rotation times species-zero
inclusion. Commutation with its range projection kills
the first rotated coordinate and compression identifies
all the others. Thus the [two exterior projections](TILT.md#projecting-the-two-exterior-bits)
with position probabilities $p_j$ satisfy
$$
 d_*^t u_n=(1-p_n)B_x^{n-1} A_z,\qquad
 d_*^t u_0=(1-p_0)A_x^{n-1} B_z.
$$
Only edge $n$ can change the last coordinate, and only
edge one changes the first bit coordinate.

Write $M$ for the unmodified transfer and $M_\perp$ for
its restriction to the orthogonal complement of $d_*$.
Expansion of the determinant in an adapted orthonormal
basis gives
$$
 \det(M+\tau u_n u_0^t)=
 \tau\det(M_\perp)\,(d_*^t u_n)(d_*^t u_0)/N^2.
$$
In particular if either Gram matrix is diagonal or has
equal diagonal entries, this change still cannot
produce $n$ simple crossings per slope sign. For any singular
transfer $T$ the polynomial $\det(T+zT^t)$ is identically
zero or loses its constant and top coefficient, hence
has at most $n-2$ nonzero roots with multiplicity.
Other cases can lift the common null direction.

## Checks

Run `python3 mass.py` here with
[python-flint](requirements.txt), under a second.
The [test](mass.py) checks exact ranks and polynomial null
vectors, then the frame transport and both exterior
components with balls for seven walks at $n=2,4,6$,
including repeated excited roots. [Output](mass.txt).
Codex GPT-6, 2026-12-19. No independent review.
