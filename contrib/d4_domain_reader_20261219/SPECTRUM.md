# The full read preserves a qubit per tape bit

**[Proved, compressed four-state chain.]** Keep the
[domain bond](README.md) with $w,g>0$. For each $n\ge1$
the isolated $n$-bit path has an exactly $2^n$-dimensional
ground space, including at $g=w$. Its full characteristic
polynomial is a $2^n$-th power. Both facts hold also with
a uniform species mass $m$ in the paths, obtained by adding
$m(|H_0\rangle\langle H_0|-|H_1\rangle\langle H_1|)$ to
the physical bond. In the ground-dimension statement below
for equal hops the direct trigonometric calculation is for
$m=0$ and the endpoint argument covers all $m$.

With $m=0$ and equal ordinary and bit-changing amplitudes
a polynomial price window selects every $n$. There are
also explicit open, unequal-amplitude windows for each
$n$. This is a flat ground space in the leading operator.
The cells still do not interact.

## A linear-degree recurrence

Write $k=n+1$ for the number of path positions. Remove
the cell price. Apply the prefix sign from the
[edge read](../edge_readout_20261219/README.md#exact-form-and-duality).
Edge $i$ becomes $E_i=-wI+g\Gamma_i$, where
$\Gamma_i=X_c Z_1\cdots Z_{i-1}X_i$ and the species
Pauli matrix $Z_c$ is positive on species zero.
$Z_c,\Gamma_1,\ldots,\Gamma_n$ are pairwise anticommuting
Hermitian involutions, with zero trace. Let
$$
 A=w^2+g^2,\qquad B=w^2-g^2,\qquad C=2wg.
$$
Use $D_0=1,D_1=x^2-m^2$, $a_1=x,b_1=m,v_1=()$. At the
$j$-th edge append a vertex by
$$
\begin{aligned}
 D_{j+1}&=(x^2-m^2)D_j-2x A a_j-2m B b_j+B^2D_{j-1},\\
 a_{j+1}&=xD_j-Aa_j,\qquad b_{j+1}=mD_j+B b_j,\\
 v_{j+1}&=(Bv_j,-C a_j).
\end{aligned}                                                       \tag{2}
$$
For the first $j$ vertices, using all $n$ data qubits even
when some are spectators, the terminal block of
$(x-K_j)^{-1}$ and the determinant of $x-K_j$ are
$$
 \frac{a_j+b_j Z_c+v_j\cdot\Gamma}{D_j},\qquad D_j^{2^n}.
$$
Here $K_j$ includes the mass. For the induction,
$a_j^2-b_j^2-v_j\cdot v_j=D_j D_{j-1}$. Sandwiching the
numerator by $E_j$ multiplies all old vector entries by
$B$ and sends its scalar to $a_j(A-C\Gamma_j)$.
Taking the Schur complement of the old vertices therefore
gives $(a_{j+1}-b_{j+1}Z_c-v_{j+1}\cdot\Gamma)/D_j$.
Its scalar square minus vector square before division is
$D_j D_{j+1}$ by (2) and $A^2-C^2=B^2$.
The two signs of a nonzero real Clifford vector have
multiplicity $2^n$ each. Inversion and the block determinant
formula prove both identities, initially off the poles
and then by rational continuation. In particular only
four scalar entries are needed for the spectral recurrence
and $D_k$ has degree $2k$.

## Ground multiplicity and physical endpoint maps

Each new vertex strictly lowers the bottom. For the first
extension, a ground vector of $m Z_c$ has a nonzero
coupling to the second vertex for some choice of vector,
since $E_1^2=A-C\Gamma_1$ has expectation $A$ on a fixed
species. In general, by induction, the previous ground
space maps at its terminal onto one eigenspace of a unit
Clifford vector in the old generators and $Z_c$.
The new $\Gamma_j$ interchanges its two signs. Hence the
norm squared after applying $E_j$ is $A$ times the old
terminal norm squared. Mixing a ground vector with this
new component strictly lowers its Rayleigh quotient.

At the new ground eigenvalue $x$ the preceding inverse
exists and is negative definite. In particular $a_j/D_j$
is its strictly negative normalized terminal trace, so
the last entry of $v_{j+1}$ does not vanish. The Schur
complement in the proof of (2) is singular and has
precisely one sign of the unit Clifford vector as kernel.
The eliminated components are uniquely reconstructed
from the terminal, proving the induction and the
multiplicity. This also explains why the flat subspace
has the capacity of $n$ bits. More precisely the residue
of the terminal inverse is a positive multiple of the
sign projector. Its compression to either species is
a positive scalar times the identity on all the bits,
since the last vector entry is nonzero. Undoing the prefix
sign preserves this property. Projecting onto an endpoint
and a specified species thus identifies the full ground
space with the physical tape by a scaled unitary. The
same argument in reverse starts from the other endpoint.

## Equal strengths

Take $m=0$, $g=w=1$ and write $f(n)$ for minus the
lowest energy. The bipartite path has symmetric spectrum.
For $x>0$ set $y=x/\sqrt A$. Equation (2) reduces to
$$
 D_{j+1}=(x^2-A)D_j-Ax^2D_{j-1}.
$$
Writing $y-1/y=2\cos\theta$ gives
$$
 \frac{D_k}{(x\sqrt A)^k}
 =\frac{\sin((k+1)\theta)+y^{-1}\sin(k\theta)}{\sin\theta}.
$$
For $y-1/y\ge2$ the hyperbolic continuation (or its limit)
is positive. For $k=n+1\ge2$ the largest root is therefore
$$
 \begin{aligned}
 k\theta+q(\theta)&=\pi,\quad
 q(\theta)=\arcsin(\sin\theta/\sqrt2),\quad 0<\theta<\pi/2,\\
 f(n)&=\sqrt2\,(\cos\theta+\sqrt{1+\cos^2\theta}).
 \end{aligned}                                                       \tag{3}
$$
Indeed the numerator equals $\sqrt2\sin(k\theta+q)$,
and the phase increases from zero past $\pi$. Put $f(0)=0$.

The increments of $f$ are positive and strictly decreasing.
For real $k\ge2$ write $s=\sin\theta,c=\cos\theta$,
$u=\sqrt{1+c^2}$. Then $q'=c/u$, $q''=-s/u^3$ and
$d\theta/dk=-\theta/(k+q')$. Thus
$$
 \frac{df}{dk}=\frac{f\,s\,\theta}{u(k+q')},\qquad
 \frac{d}{d\theta}\log\frac{df}{dk}
 =-\frac{s}{u}+\cot\theta+\frac{cs}{u^2}
                +\frac2\theta-\frac{q''}{k+q'}>0.
$$
Here $2/\theta>1\ge s/u$. The first increment is
$f(1)=2$, larger than any later one since $f<2+\sqrt2$.
Also $\theta\sim\pi/k$, so these formulas give
$df/dk=\Theta(k^{-3})$ and $-d^2 f/dk^2=\Theta(k^{-4})$.
Use [the same price rule](README.md#choosing-any-length-with-g0)
with this $f$. Its midpoint slack $\sigma$ is
$\Theta(n^{-4})$ and its width in $\mu$ is $\Theta(n^{-3})$.
The selected leading ground dimension on $L=(n+4)J$
is now $(n+4)2^{nJ}$.

## Explicit open windows

For either reference $g_*=1$ above or the
[ordinary path](README.md) at $g_*=0$, keep $w=1,m=0$.
Use its midpoint price $\mu_*$ and its $r,\sigma$ at the
chosen $n$. For $g>0$ the conclusion on length and
$2^{nJ}$ data states per translate still holds throughout
$$
                 2|g-g_*|+|\mu-\mu_*|<\sigma/5.                  \tag{4}
$$
The minimum cell energies $e(k)$ including the price
change by at most the left side $\delta$, independently
of $k$, by the row bound on the change in hopping.
Use the new slope $r'=-e(n)/(n+4)>0$ since $r>\sigma$.
For $k\ne n$ the slack loses at most
$\delta(1+(k+4)/(n+4))\le(2+1/5)\delta |k-n|$.
This proves selection for all sizes at once in the
compression. In particular one can retain $B\ne0$,
so that the vector recurrence (2) carries all earlier
edges. At $B=0$ only its last edge survives. These
facts alone do not implement a two-tape return.

## Reproduction

Codex GPT-6, 2026-12-19. No independent review. Run
`python3 spectrum.py` here with NumPy, about a second.
The [script](spectrum.py) checks the polynomial identity
and compares all roots including multiplicities against
the literal walk for $1\le n\le5$ at three settings. It
also checks the phase formula and tabulates prices and
slacks through $n=128$. [Output](spectrum.txt).
