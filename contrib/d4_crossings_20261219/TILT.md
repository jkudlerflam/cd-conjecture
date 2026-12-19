# Tuning a rank-one link with the two exterior bits

**[Proved, high then weak limits at fixed ring size.]**
The [signed four-state chain](SIGNED.md) with
[early spectator splitting](EARLY.md) admits the
following change of its active transfer:
$$
                B\ \longmapsto\ B+\tau u_n u_0^t ,
                         \qquad \tau\in\mathbb R .               \tag{21}
$$
The vectors are computed below from the walk alone.
This adds one independent real control, preserving
all 23 generic reversible pairs and eight bond diagonal
positions, with the same optional field. It requires a
correlated variation of phases and source amplitudes
with the weak parameter. No robustness or crossing
claim is implied.

Fix any member satisfying the strict length, even
$n\ge2$, path and Clifford assumptions of that
construction. Use $L=(n+4)J$, $J\ge3$, take $U\to\infty$
first and then $\lambda\downarrow0$. In the following
sign convention the link before (21) has common
factor $-2\det D_p$ as in (13).

## Physical rule

Write $s=\lambda^{1/5}$, $R(\theta)=\exp(-i\theta Z/2)$
and $S(\theta)=\cos\theta\,X+\sin\theta\,Y$. In the
[physical modification](SIGNED.md#physical-modification)
replace the X-group rotation by $R(\pi/4-s)$
and use $R(s)$ on the Y group. Thus $U_x,U_y$
are the product rotations in XY and YX order.
Use the new species phases
$U_x H_j=c_j H_j$ in the same walk rule $c_k/c_j$
for an incoming $j$ and outgoing $k$. This keeps the
ordinary free bits in their original bases. The wall
test now uses $S(s)\otimes S(\pi/2-s)$. Keep the two
rotated wall labels and the price as before.

Change the first column vector $p$ in the source to
$p+A s^3 q$, **without renormalizing**, retaining
$r q$ for the second column. These are the original
$p,q$ in wrong-pair coordinates from the signed
calculation. Set
$$
      d_0=2\langle q|(G_+-G_-)/2|p\rangle,\qquad
      A=-2\tau\det D_p/d_0 .
$$
The [interval check](tilt.py) gives
$d_0=0.43401602390540$ to the displayed precision.
Keep the physical spectator bond exactly
$-e\lambda(P_{XX}+P_{YY})(X\otimes Y)$ with $e>0$.

## Where the additional term enters

After the high limit the Hamiltonian is, in the
rotated labels, a fixed unperturbed operator plus
$\lambda V(s)$ with $V(s)$ smooth at zero. The new
exterior Pauli product is $S(s)\otimes S(\pi/2-s)$
on the last free bit on the left and the first free
bit on the right, only away from both touching
heads. The contact species tests are unchanged
by conjugation. The negative return in the selected
wall element has exterior coefficient
$$
             -\lambda\big(A d_0 s^3+O(s^6)\big)
$$
because the original diagonal exterior element
vanishes. All its non-exterior contributions still
compress to a scalar on ground paths, even before
selecting spectator states. The projected spectator
term gives exactly $\lambda F_0$ there. A bond
touching a head has zero compression on it, and the
selected Bell label has zero one-spin means at
every $s$. Off-diagonal wall terms of this bond
need only be included in $V(s)$.

Eliminate the order-one gap of walls and paths.
Its second coefficient changes by $O_L(s)$ in norm
from the value at zero by continuity with bounded
derivative. The first coefficient modulo a scalar
is $F_0+O_L(s^3)$, including the exterior perturbation.
In units of $\lambda$, the gap of $F_0$ stays open
at fixed size. Eliminating its excited states thus
costs $O_L(\lambda(s^3+\lambda)^2)=O_L(\lambda^2 s)$
in physical energy beyond direct projection. This
justifies using the [unmodified second return](EARLY.md)
and computing the new order-two term only from
the direct exterior projection.

## Projecting the two exterior bits

Use the [common rotation coordinates](../d4_domain_reader_20261219/PAYLOAD.md#a-common-real-coordinate-system).
At position $j$ the ground amplitude is
$\sqrt{p_j}\,U_j W$ up to scalar sign, where $p_j$
is the position probability, $W$ is species-zero
inclusion and $U_j$ is the Clifford rotation there.
Let $T_j$ represent conjugation by $U_j$ on
$(Z_c,\Gamma_1,\ldots,\Gamma_n)$,
$\Gamma_i=X_c\alpha_i$. The vectors in (21) are
$$
   (u_n)_k=\sum_{j<n}p_j(T_j)_{n k},\qquad
   (u_0)_k=\sum_{j>0}p_j(T_j)_{1 k},
              \qquad 1\le k\le n .
$$
Indeed $Z_c\alpha_i=iY_c\Gamma_i$, the rotations
commute with $Y_c$, and the zeroth component in
$iY_c U_j^\dagger\Gamma_i U_j$ vanishes between
$W^\dagger,W$. This proves the row formulas after
inserting the position tests. These linear
combinations of active Majoranas preserve the
spectator ground factor.

In the physical data coordinates the left $X_n$
and right $Y_1$ are individually odd in spectator
parity, as in [the signed exterior test](SIGNED.md#why-the-exterior-term-is-harmless-at-this-order).
They disappear under the separate final projections.
The left $Y_n$ on $j<n$ is unchanged by the prefix
gauge and equals $-i C Z_c\alpha_n$, where
$C=Z_c P_b$ commutes through the ground rotations
and reduces to tape parity. The right $X_1$ on
$j>0$ becomes $-Z_c\alpha_1$. They therefore compress,
with their position tests, to
$i\alpha(u_n)P_b$ and $-\alpha(u_0)$ respectively.
Their product is minus the spin link
$(\alpha(u_n)P_b)\otimes(i\alpha(u_0))$.
It has coefficient $\sin^2 s$ in the tilted product.
Since $\lambda s^3\sin^2 s=\lambda^2(1+O(s^2))$,
the two minus signs give $A d_0$ multiplying this
link at second order. This is exactly (21).

## Calculation

In [the frame routine](cross.py) each scalar-plus-vector
step records the squared norm $D$ of the unnormalized
rotor on the current sign space. For the hop the
symmetric factor used in the code has an extra scale
$2\sqrt{p^2+q^2}$ with $p,q$ the two real rotation
coordinates of that routine. Divide its recorded
squared norm by $4(p^2+q^2)$. For the suffix inverse
divide by the squared suffix determinant. Multiplying
these ratios from the left endpoint gives the relative
position probabilities. The [implementation](tilt.py)
checks their normalization against the terminal residue
and evaluates the vectors in ball arithmetic.

Run `python3 tilt.py` with NumPy and
[python-flint](requirements.txt) here in under a second.
The independent dense check uses all $2^n$ ground
columns of an asymmetric walk with a group field
for $n=2,4,6$. It checks both operator signs and the
complete data matrices to $10^{-10}$. [Output](tilt.txt).
Codex GPT-6, 2026-12-19. No independent review.

The [single varying axis](ONE_AXIS.md) achieves
the same signed change with square-root variations
and a smaller error estimate. Its proof includes
the extra return through the spectator gap.
