# A linear express penalty suffices for the scalar wall comparison

**[Proved at scalar order.]** Take the eight-state wall Hamiltonian with
ordinary and express walks of magnitudes $w$ and one, carrier mass four,
and the unit left termination. Let $0<w\le1$, $D\ge1$, and $M=n+2$
be the target number of bulk sites between successive walls. The scalar
comparison works for $D=8M$ at every $M\ge1$, including equal walk
magnitudes. Smaller choices can satisfy the explicit inequality below.
The separate large-rail proof of growing band count chooses $w,D$
for the bands as well. Wall selection at fixed microscopic coupling in
the thermodynamic limit requires control of higher-order defect energies.
[Original sector proof and notation](../d8_wall_band_20261204/SELECTOR.md)

Write $F(m,l)$ for the diagonal two-carrier resolvent at a junction
with $m,l$ bulk sites, and $\delta(m,l)=F_\infty-F(m,l)$.
The following bounds include arbitrary neighbours $m,l\ge1$:

$$
\delta(m,l)\ge b_m=\frac{c_w}{(D+9)^{2m}},\quad
c_w=1-\frac1{4-2w},\qquad
\delta(M,M)\le B_M=\frac3{(D+4)^{2M}}.
$$

First replace the finite left tree by its semi-infinite express arm while
keeping the right tree. In a right spectral channel $E$ put $b=D+4+E$.
Both carrier trees have energy at least one by row sums, including at
$w=1$. The pure left tip Green function $r$ satisfies $r=1/(b-r)$.
The finite function starts at $x=1/(b+1-\eta_m)$, where the ordinary
arm Green function obeys $0<\eta_m\le 1/(4-2w)$, and undergoes $m-1$
iterations of $f(y)=1/(b-y)$. Thus

$$
r-x=(1-\eta_m+r)rx,\qquad r-f(y)=rf(y)(r-y).
$$

The initial deficit is at least $c_w/(b+1)^2$, and every multiplier
is at least $b^{-2}$. At the right data endpoint the spectral
probability has mean **exactly four**, its diagonal matrix entry for
every $l$. Jensen's inequality for $(D+5+E)^{-2m}$ now gives $b_m$.
The initial deficit is at most $2r^2$ and each multiplier at most
$r^2$. Since $r\le1/(b-1)\le1/(D+4)$, the left replacement costs at
most $2/(D+4)^{2m}$.

Next replace the right tree, averaging over the infinite left spectrum
$E\in[D+2,D+6]$. Put $c=E+4$, $d=E+4+D$, and denote the
length-$j$ endpoint fraction for hop $h$ and diagonal $s$ by
$G_j^h(s)=1/(s-h^2G_{j-1}^h(s))$, starting at $G_0=0$. Its positive
limit $G$ obeys

$$
0\le G-G_j\le G(hG)^{2j},\qquad G\le 1/(s-h).
$$

The denominator at the right data root is
$c-w^2G_{l-1}^w(c)-[d+1-G_{l-1}^1(d)]^{-1}$. Both root Green functions
are at most $1/(D+3)$, using the lower bound one for each tree.
The finite and infinite express-root functions are at most $G^1_\infty(d)$.
Taking their difference first and then the right-root difference shows
that the right replacement is nonnegative and at most

$$
\frac1{(D+3)^2}\left[
  \frac{w^{2l}}{(D+5)^{2l-1}}+
  \frac1{(2D+5)^{2l+1}}
\right]\le (D+4)^{-2l}.
$$

For the last inequality multiply by $(D+4)^{2l}$. The numerator is
at most $D+4+1/(2D+5)<(D+3)^2$. Combining both replacements gives
the claimed diagonal bound.

Use $\kappa=5B_M$ and $\nu=2F(M,M)-(M+1)\kappa$ for the chemical
potential in units of $\lambda^2$. The original comparison charges the
possible energy loss of a target interval preceding a defect to that
defect. Each wrong isolated interval then costs at least $B_M$ if
$2b_{M-1}>5(M+1)B_M$. For $D=8M$ the ratio on the left divided by
$B_M$ is at least

$$
\tfrac13(D+4)^2
\left(\frac{D+4}{D+9}\right)^{2M-2}
\ge \tfrac13(D+4)^2 e^{-10(M-1)/(D+4)}
> (8M+4)^2/12 > 5(M+1).
$$

Here $c_w\ge1/2$. There is no short interval to check at $M=1$.
Adjacent walls already cost energy at first order, and the same
few-wall and wall-free comparisons as in the original proof apply
on sufficiently long compatible rings. This improves the penalty
needed for the scalar theorem and leaves the independent conditions
on the Fermi band to be checked at the chosen parameters.

For $M=13$ the first integer $D$ accepted by this particular inequality
is 41 at $w=1/2$ and 44 at $w=1$. An exact solve of the original
two-carrier matrices also checked 110 finite junction energies across
three smaller targets, including two with equal walks.
[Exact checks](scalar_checks.json) · [Reproduce with check_scalar.py](check_scalar.py)
