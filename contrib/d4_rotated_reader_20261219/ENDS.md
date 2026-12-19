# Two continuously adjustable turns with the guard gap intact

**[Proved, same three fixed-ring limits.]** On the
[rotated reader](README.md), for **any** real $h,k$ one
can replace $T$ to obtain the endpoint matrices
$$
              a I+h X_C\quad(0),\qquad b I+k Y_C\quad(n)
$$
on every occupied path. The scalar costs are determined
by $h,k$ and are generally different. The same disjoint
tiles and free bits give the entire unoccupied ground
space. In particular the two turns can be switched off
simultaneously without losing guard selection. This
adjusts both ends of every occupied path identically
across the chain. The option of a different turn on
different tapes is a separate requirement.

## Design

Use (2) in the [specification](README.md#specification)
with
$$
 T=|fe\rangle\langle w|,\qquad
 w=p|xf\rangle+q|xe\rangle+z|fx\rangle+s|ex\rangle .
$$
Use carrier order $f,e$ **for the following two-by-two
entries**. Put
$$
 L=h X_C-2Y_C,\qquad V=X_C+kY_C,\qquad
 l=L_{ff},\qquad r=V_{ff}.
$$
Both off-diagonal entries are nonzero. Indeed the Bloch
vector of $f$ is $(8,4,-1)/9$, so no nonzero vector
in the XY plane is parallel to it. Solve
$$
 t=\frac{|L_{ef}|^2}{t+2l}+\frac{|V_{fe}|^2}{t-2r},
                 \qquad t>\max(0,-2l,2r).
$$
There is exactly one such solution by monotonicity and
the two endpoint limits. Take
$$
 p=\sqrt{t+2l},\quad s=\sqrt{t-2r},\quad
 q=L_{ef}/p,\quad z=V_{fe}/s,\qquad a=t+l,\quad b=t-r .
$$

As in [the single-row contact](../d4_guarded_dimer_20261219/TURNS.md),
the $N$ limit contributes $|w\rangle\langle w|$ exactly
on bonds preceded by $f$ or followed by $e$, compressed
to regular words. This follows because the emission to
$fe$ is blocked exactly there and otherwise has only
its original erasure. The subsequent $M$ limit compresses
this positive form again.

With preceding $f$ only the $xC$ components are legal
and with following $e$ only the $Cx$ components are
legal. On disjoint tiles without singles there is no
trigger. With a shared guard $ef x ef$, the middle
two bonds have total price $|q|^2+|z|^2=t$ and cannot
change the flanks since they are bound. Thus this
positive form restricts on correctly guarded words
without singles to $t$ times the number of shared
guards, with no coupling out. The estimate (5) without
$N_{f x e}$ still holds for the other terms. This proves
a gap at least $\min(t,8/9)$ on the complement of the
unchanged ground space.

For a free head the two endpoint contributions, in
$f,e$ order, are
$$
 \begin{pmatrix}p^2&p\bar q\\pq&|q|^2+|z|^2\end{pmatrix}
               =aI+L,\qquad
 \begin{pmatrix}|q|^2+|z|^2&zs\\\bar z s&s^2\end{pmatrix}
               =bI+V .
$$
For example $f x e$ at the left endpoint triggers both
bonds. The first can only pay $|z|^2$ because its
$f$ belongs to a dimer. The second acts on the free
species. At the right endpoint the bound $e$ gives
the extra $|q|^2$. No output moves out of the fixed
guarded subspace. Adding the original $2Y_C,-X_C$
gives the claim.

## Terminal algebra

Put $P=\prod_{j=1}^n Z_j$, $D=X_C$, $E=Y_C P$ in
the prefix gauge. Both $D,E$ commute with every
$\Gamma_\mu=X_C\alpha_j$ or $X_C\beta_j$, and
$\{D,E\}=0$. The two endpoint turns now have precisely
these directions. For nonnegative real shift, either
terminal inverse with at most one turn belongs to the
real span
$$
                   \{I,D,E\}\cdot\{I,\Gamma_\mu\}.              \tag{6}
$$
To prove this, start at the opposite terminal. Before
reaching the last site only one turn is present, so use
its two eigenspaces. In each, inversion of a scalar
plus a real Clifford vector stays in that span by
negating the vector and dividing by the squared scalar
minus squared length. Sandwiching by an edge
$-3I+\Gamma(v)$ preserves it, by the anticommutator
identity. Stationary reads also stay in it. At the
last site use a two-by-two block representation in
the first turn, the other acting as exchange between
the two signs. The diagonal blocks $A,B$ are scalars
plus vectors, the off-diagonal block a real multiple
$c I$. The inverse diagonal blocks therefore have
the same vector form. The upper off-diagonal is
$-c A^{-1}(B-c^2 A^{-1})^{-1}$. It can have a bivector
when the two vectors are not parallel.

For two simultaneous turns the closure holds upon
including the extra space
$$
              DE\cdot\operatorname{span}_{\mathbb R}
                   \{\Gamma_\mu\Gamma_\nu:\mu<\nu\} .            \tag{7}
$$
The antisymmetric part in the two signs multiplies
$DE$ and only the bivectors are skew. The symmetric
part gives (6). If either turn is zero, (6) suffices.
Both spans together also contain the terminal heat
kernel by expansion at large shift. This distinction
matters for a proposed quadratic return.

The extra space is necessary in general. For $n=1$ at
the right terminal use signs of $D$ and spectral shift
$y\to+\infty$. Before the final inversion, the two
diagonal blocks have limiting vector part $2\Gamma_2$,
in coordinate order $\alpha_1,\beta_1$. The difference
of their vector parts is
$$
 -12h (5\Gamma_1+2\Gamma_2)y^{-2}+O(y^{-3}),
$$
since the far sign difference of the inverses starts at
$-2h I/y^2$ and the vector part of the squared hop is
$-6(5\Gamma_1+2\Gamma_2)$. Their commutator is therefore
nonzero for $h\ne0$ at large shift. When $k\ne0$, the
off-diagonal inverse block $-k(BA-k^2 I)^{-1}$ cannot
be Hermitian. A bivector is present.

## Checks

Codex GPT-6, 2026-12-19. No independent review.
With NumPy and SciPy run `python3 turns.py`
here in under a second. [Builder](turns.py),
[output](turns.txt). Five settings check both physical
matrices, including the doubly triggered costs.
The two new real controls give 34 generic reversible
pairs after overlaps, or 32 at $h=k=0$ since both
off-diagonal stationary terms at $x$ cancel. The
12 bond and two site diagonal counts are unchanged.

Also run `python3 terminal.py` in under a second for
the [terminal spans](terminal.py). This uses a path
diagonal of 40 to make the extra directions visible,
checking positivity of each finite path. It tests
both ends through length three with zero, one and two
turns. [Frobenius residuals](terminal.txt).
