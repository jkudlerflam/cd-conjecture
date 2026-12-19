# An estimator that keeps boundary images

## Transport equation

**[Proved, conditional]** Suppose that the leading four probe
components propagate by $\partial_t O=-V\partial_x O$ in the
interior with an invertible change of basis to four signed
velocities. This is stronger than the [current expansion](README.md)
in requiring closure on the measured space. It allows reflected
waves at the ends. Denote by $C$ a stationary equal-time, separated
connected matrix with the left probe indexing rows. Write $D=\dot O$
and let a prime act on the right coordinate only. Then
$$
 C_{OD}=-C_{OO}' V^T,\qquad
 C_{DD}=-C_{DO}' V^T=-C_{OO}''(V^T)^2 .
$$
These identities follow by acting on the right and moving one
time derivative through a stationary expectation. They remain
linear after spatial averaging with the same weights. They require
no model of the contact terms, wall reflection matrix, or spatial
shape of an image.

For the lattice version form
$$
 T=-(W C_{OO}')^{-1} W C_{OD},\qquad
 S=-(W C_{OO}'')^{-1} W C_{DD}.
$$
If the errors in the averaged right hand identities are little-oh
of the smallest singular values of the corresponding averaged
derivative matrices, then $T\to V^T$, $S\to(V^T)^2$ by the inverse
norm bound. In particular the eigenvalues converge as multisets.
Use a separate test of $W(C_{DD}+C_{DO}'T)$ and of
$W(C_{DD}+C_{OO}'' T^2)$. The test of the second identity with
the fitted $T$ does not use a second fitted matrix. Loss of
conditioning or failure of the closure tests limits the inference.

[Implementation](speeds.py) uses six convolutions of a normalized
$w$-site box centred in total at separation $r$, order-six centred
seven-point differences before averaging, and equal weights on
four left anchors. The window has radius $3(w-1)$ before
differencing. The three reported relative errors are
$$
 \frac{\|W(C_{OD}+C_{DO})\|}{\|W C_{OD}\|+\|W C_{DO}\|},
 \quad\frac{\|W(C_{DD}+C_{DO}' T)\|}{\|W C_{DD}\|},
 \quad\frac{\|W(C_{DD}+C_{OO}'' T^2)\|}{\|W C_{DD}\|},
$$
in Frobenius norm (station, closure, defect).

## Exact open-chain calibration

**[Proved]** Consider a separate number-conserving free fermion
chain of length $L$ with one orbital per site. Write $C_0$ for
half the open path adjacency and set
$$
 h=2(C_0-\cos a)(C_0-\cos b),\qquad 0<a<b<\pi .
$$
Fill the strictly negative levels. This is a two-state model
with hopping to distance two and end potentials. Its four bulk
Fermi points are $p=\pm a,\pm b$, with velocities
$v(p)=-2\sin p(2\cos p-\cos a-\cos b)$. Take the four local
fermion bilinears with diagonal plane-wave symbols
$$
 f(p)=(1,\cos p,\sin p,\sin 2p)^T,
$$
using density, the symmetric averages over the adjacent bonds
for cosine and sine, and the sine from the left neighbour to
the right neighbour. A single directed hopping coefficient
is $1/2$ for cosine and $-i/2$ for sine, completed by its
adjoint. Write $F$ for the matrix with columns $f(p)$. It is
invertible by separating sums and differences of opposite columns,
since $\cos a\ne\cos b$ and neither sine vanishes.

Use a fixed number of consecutive anchors, with the left position
$x$ and all sampled right positions $y$ satisfying
$x, y-x, L+1-y\ge cL$ for fixed $c>0$. Take $w\asymp L$.
For these choices,
$$
 T=F^{-T}\operatorname{diag}(v(p))F^T+O(L^{-1}),\qquad
 S=F^{-T}\operatorname{diag}(v(p)^2)F^T+O(L^{-1}).
$$
In particular the method retains the speeds when both boundaries
affect the leading signal, even if one averages very few *left*
positions. We give details because a left oscillatory image
survives the right filter.

### Proof

Use one-based indices and $N=L+1$. The occupied sine waves
have indices $l,\ldots,u$ with $a<\pi m/N<b$. Summing their
products gives the Fermi projection
$$
 P_{xy}=K(y-x)-K(y+x),\qquad
 K(z)=\frac{\sin(p_b z)-\sin(p_a z)}{2N\sin(\pi z/(2N))},
 \quad p_a=\frac{\pi(l-1/2)}{N},\
 p_b=\frac{\pi(u+1/2)}{N}.
$$
The two edge phases are within $O(1/L)$ of $a,b$.
For disjoint bilinears $A,B$ Wick contraction yields
$-\operatorname{tr}(APBP)$ since the occupied-to-empty contraction
is $\operatorname{tr}(PA(I-P)B)$ and $AB=0$.

Expand each sine into signed carriers. Each amplitude
$g(z)=[4N\sin(\pi z/(2N))]^{-1}$ and its $m$th derivative are
$O(L^{-1-m})$ in the sampled region, also for any fixed shifts
from the local supports. Terms of nonzero total right frequency
have frequency bounded away from $0\bmod 2\pi$. After filtering
they are $O(L^{-8})$ or smaller. Indeed in the six independent
box sums, summation by parts once per variable gives six factors
$O(L^{-1})$ on the $O(L^{-2})$ smooth product. Each difference
on the amplitude pays the same power as a lost summation
at the endpoint. This holds also for finitely shifted terms,
including discrete differences and commutators of fixed order.

For zero total right frequency fix a signed edge $p$ using its
finite-size value. Put $A_0=g(y-x)$, $B_0=g(y+x)$ and
$f_e=(f(p)+f(-p))/2$. Up to the overall minus sign, its
contribution to $C_{OO}$ is
$$
 \left[A_0^2 f(p)+B_0^2 f(-p)
             -2 A_0 B_0\cos(2px) f_e\right] f(p)^T
$$
to leading order. This follows by keeping the phases of local
shifts and using the unshifted smooth envelopes. The left
matrix element between $p$ and $-p$ is $f_e$ because the
centred real hopping has symbol $\cos p$ between those waves
and each imaginary antisymmetric hopping has zero matrix element.
The envelope replacement error after $m$ right derivatives
is $O(L^{-3-m})$ by Taylor's theorem.

For clarity the same counting applies to time derivatives.
Represent the uniform right pair of carriers by a bra at
$p+\delta_1$ and ket at $p+\delta_2$, where each $\delta$
acts as a signed envelope derivative in the Taylor expansion
of the finite shift operators. The commutator at the right
multiplies its form factor by
$i[h(p+\delta_1)-h(p+\delta_2)]$ with
$h(k)=2(\cos k-\cos a)(\cos k-\cos b)$.
The linear term is $-v(p)i(\delta_2-\delta_1)$, precisely
$-v(p)$ times the derivative in $y$. Equivalently expand
each finite translation of each carrier envelope through first
order and sum its constant and linear coefficients. The
constant difference cancels. Squaring the difference for
two derivatives gives the squared linear part through degree two.
The discarded terms cost $O(L^{-3-m})$ for $m=1,2$ by the same
derivative bounds. Stationarity replaces the two-sided time
derivative by minus the second right derivative. The centred
differences reproduce the leading spatial derivatives within
the stated errors. Replacing $p$ by its limiting value in the
form factors and velocities also fits the error. Keep the
actual finite-size phase in $\cos(2px)$.

It remains to bound the inverse. Separate the two columns of
opposite signs for each edge into even and odd combinations.
In the corresponding $F$ basis the leading coefficient factors are
$$
 A_0^2+B_0^2-2A_0 B_0\cos(2px),\qquad A_0^2-B_0^2.
$$
The first is a convex combination of $(A_0\pm B_0)^2$.
The second equals $(A_0+B_0)(A_0-B_0)$.
Throughout the sampled region $A_0>B_0>0$,
$-A_0'>|B_0'|$ and $A_0''>|B_0''|$ because
$y-x<\min(y+x,2N-y-x)$ and the cosecant and its absolute
first and second derivatives decrease up to the midpoint.
All strict differences have uniform margins on the compact
scaled domain after the appropriate power of $L$ is removed.
Consequently both factors have negative first and positive
second derivatives with magnitudes comparable to $L^{-2-m}$
for derivative $m=1,2$. Positive averaging preserves these bounds,
regardless of the left phases. Invertibility of $F$ now gives
the same lower singular value orders. Division of the derivative
errors by these bounds proves the formulas.

## Reproduction and scope

**[Numerical]** Run `python3 calibrate.py` in this folder with
NumPy (under one second) for [the table](calibration.txt). At
$a=0.149\pi$, $b=0.61\pi$ the known speed magnitudes are
1.11098 and 2.31676. With $L=1024$, $r=288$, $w=65$ both anchor
groups recover them within 0.003. The infinite-bulk formula
applied at these fixed fractions of the open length retains
visible image biases. At $L=128$, $r=36$, $w=9$, even the
transport estimate misses the slower speed by up to 0.029.
These numbers calibrate one free comparison chain only.
The four-term interacting chain requires its own tests.
Argument and numerical check by Codex (GPT-6), no independent review.
