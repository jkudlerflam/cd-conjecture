# A uniform entropy estimate for shrinking Fermi intervals

**[Proved.]** Work in the complex doubled sea. Let
$E_\ell$ project onto $\ell$ consecutive whole cells,
and $P$ be a translation-invariant orthogonal projection
on a fixed number of orbitals. Use the same letter for
its momentum symbol. For $C=E_\ell P E_\ell$ put
$$
        S_\ell(P)=\operatorname{Tr} h_2(C),\qquad
        B_\ell(P)=\operatorname{Tr}\sqrt{C(I-C)} .
$$
Write $S_*(m),B_*(m)$ for a single scalar half-circle
sea at length $m$, including value zero at $m=0$.

Suppose the jumps lie in finitely many disjoint momentum
arcs of fixed positive lengths with positive separation,
at a fixed positive distance from their endpoints.
Outside the arcs and across their endpoints the symbol
is uniformly smooth. In each arc suppose a uniformly
smooth unitary basis makes $P$ constant diagonal except
for one entry. That entry is either

* a single step in either direction, or
* an interval indicator of length $h_j$, or its
  complement, including the empty interval.

Uniform smoothness here can mean bounded derivatives
through order six on fixed slightly enlarged patches.
Assume the intervals of the second kind are short enough
that their concentric doubles stay inside their respective
arcs. With $s$ single steps, set $m_j$ equal to a nearest
integer to $\ell h_j/\pi$. Then
$$
     S_\ell(P)=\frac{s}{2} S_*(\ell)
                 +\sum_j S_*(m_j)+O(1).                         \tag{18}
$$
The same additive estimate holds for $B$, and for
any fixed integer Rényi entropy of order at least two
in place of the von Neumann entropy. The errors are
uniform even when $\ell h_j$ stays bounded or shrinks.
In particular $B_\ell(P)=O(1+\log\ell)$ and
the symbol has uniformly bounded variation.

## A local comparison in momentum

Compare singular values of
$$
                         P E_\ell(1-P).
$$
The nonzero eigenvalues of $P E_\ell P$ and
$E_\ell P E_\ell$ coincide. Thus the required sums
are functions of the singular values $x$ of this
off-diagonal block. For $B$ sum $x$ directly, and
for $S$ sum $h_2((1-\sqrt{1-4x^2})/2)$. As in
[the singular-value comparison](../uniform_pencil_20261219/ENTROPY.md#4-entropy-comparison)
these functions and their stated Rényi analogues are
Lipschitz on $[0,1/2]$. Hence a trace-norm error
$O(1)$ in comparing blocks suffices. Restrictions to
rectangles with disjoint output and input supports
give a direct sum. Each diagonal rectangle restriction
has norm at most $1/2$ since it compresses the block.

In momentum with measure $dk/(2\pi)$, $E_\ell$ has
kernel, up to separable phases,
$$
                D_\ell(k-q)=\frac{1-e^{i\ell(k-q)}}
                                      {1-e^{i(k-q)}} .
$$
A uniformly smooth kernel on a fixed patch has bounded
trace norm there. Indeed cut it off on an enlargement,
expand in a double Fourier series and sum absolute
coefficients by integration by parts twice in each
variable. The bound survives multiplication by
separate bounded functions of the two arguments,
including indicators on varying subintervals and
the two phases of the numerator. Matrix sizes are fixed.

Retain just the diagonal rectangles of the prescribed
arcs. All omitted pieces cost $O(1)$ in trace norm.
Away from the diagonal this follows by smoothness of
the denominator inverse, leaving $P(k)$ and $1-P(q)$
as outside factors. Near the diagonal outside the
rectangles the projection is uniformly smooth, including
at the arc edges. The product $P(k)(1-P(q))$ vanishes
on the diagonal, so the apparent pole is removable
with four bounded derivatives. A fixed smooth partition
near and away from the diagonal suffices. To implement
the rectangle restrictions one may split both variables
into the arcs and their complement first.

Within a retained rectangle conjugate on each side
by the local change of basis. In that basis the
factor between the diagonal projections is
$U(k)^\dagger U(q)$. Replacing it by identity again
costs $O(1)$ since the difference cancels the pole
before applying the possibly discontinuous diagonal
projections. All constant channels give zero.

For a single step we can shrink its rectangle to a
fixed-width symmetric one centered at the jump at
the same bounded cost, since the step stays away from
both ends. The resulting contribution is independent
of location, and reversal interchanges a block and
its adjoint. A scalar half-circle projection splits
into two identical such contributions up to bounded
error by the same localization. This proves the
single-step part of (18).

## Rescaling a short interval

For holes take the adjoint. For a filled interval of
length $h>0$, move its center to zero and restrict
the other variable to $[-h,h]$. This costs $O(1)$,
uniformly down to $h=0$. Indeed for $|k|\le h/2$,
$|q|>h$ the pole part of the denominator inverse,
apart from fixed factors, is
$$
       \frac1{q-k}=\sum_{j\ge0} k^j q^{-j-1}.
$$
The $j$th rank-one kernel has trace norm at most
$C\sqrt h(h/2)^j h^{-j-1/2}\le C2^{-j}$. The regular
part is smooth in a fixed neighbourhood of zero.
One may work on the full momentum circle in coordinates
$-\pi\le q\le\pi$, with $h$ small, and restrict
again to the desired arc. Lengths bounded away from
zero also follow by the single-step comparison at
both ends, or by keeping the complementary region
away from any pole.

Change variables $k=t x$, $q=t y$, $t=h/\pi$,
on the retained rectangle. The new kernel is
$t D_\ell(t z)$ for $z=x-y$, between the central
half circle $|x|\le\pi/2$ and its complement
$\pi/2<|y|\le\pi$. Let $m$ be a nearest integer to
$\ell t$ and $\alpha=\ell t-m$. With
$A_t(z)=t/(1-e^{it z})$ the difference from
$D_m(z)$ is
$$
   (A_t-A_1)(1-e^{imz})+
               e^{imz}A_t(1-e^{i\alpha z}).
$$
Both $A_t-A_1$ and $A_t(1-e^{i\alpha z})$ are
uniformly smooth on a fixed enlargement of
$|z|\le3\pi/2$ for $0<t\le1$ and $|\alpha|\le1/2$.
The pole cancels and the next poles are at distance
at least $2\pi$ from zero. Thus this replacement also
costs $O(1)$ in trace norm. The rescaled block now
gives exactly the scalar half-circle answer at $m$.
An empty interval contributes zero. This proves (18).

Finally $B_*(m)=O(1+\log m)$ for $m\ge1$ by
[the scalar bound](../uniform_pencil_20261219/ENTROPY.md).
The ordinary [fixed-sea entropy result](../d8_microscopic_matching_20261207/FREE_ENTROPY.md)
gives $S_*(m)=(1/3+o(1))\log m$. Consequently (18)
implies, uniformly as $\ell\to\infty$,
$$
 S_\ell(P)=\frac{s}{6}\log\ell+
               \frac13\sum_j\log(1+\ell h_j)+o(\log\ell).
$$
Indeed a bounded $m_j$ costs $O(1)$ and any divergent
subsequence has the stated scalar asymptotic.

Codex GPT-6, 2026-12-19. No independent review.

A [finite-section check](arcs.py) also compares the
two scalar sums at lengths 16 through 256 for seven
widths per length, including shrinking intervals.
Run `python3 arcs.py` with NumPy in under a second.
[Output](arcs.txt). These floating-point checks are
illustrative only.
