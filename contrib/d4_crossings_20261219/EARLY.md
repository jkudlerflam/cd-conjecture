# The spectator interaction can enter at first order

**[Proved, fixed-ring limits.]** For the [signed
four-state wall](SIGNED.md) one can change the last
term to
$$
        -e\lambda(P_{XX}+P_{YY})(X\otimes Y),\qquad e>0,
$$
retaining exactly the active order-$\lambda^2$ coefficient
up to a scalar. The inactive degrees of freedom now split
at the same order $\lambda$ as the wall contact. In
particular the [ten-bit member](TEN.md) can use this
simpler schedule at $e=1$. The claims and hypotheses
about even $n$, the path, spacing, and the order of the
high and weak limits are as in (13). The number of
couplings and the 23 generic reversible pairs are
unchanged. For the particular ten-bit bond the ratio
of $h_{00}$ to the spectator transition is now
$1/\lambda$ in the convention $h_{00}=1$.

## Compression at order one in the weak parameter

On regular words a spectator bond touching an object
vanishes, even between the two allowed wall labels.
At a head an X or Y flips one Z label, making the
head forbidden. At a wall the first site meets Y and
the second X from the adjacent same-group bonds.
Each anticommutes with the corresponding factor of
the new high wall test, $X\otimes Y$. Thus the
spectator term preserves the walls and acts only on
neighboring data within a tape.

In the prefix gauge on an occupied tape write
$B_i=Z_c\beta_i$, $S_i=i_{\rm im} B_i B_{i+1}$
and $N_i=|i\rangle\langle i|$ on path positions,
using $i_{\rm im}=\sqrt{-1}$. The spectator
coefficient is
$$
                  F=e\sum_{i=1}^{n-1} S_i(I-N_i).
$$
Each $B_i$ commutes with the path, and $S_i$ commutes
also with the position and terminal-turn operators.
With the path in its ground multiplet, $F$ compresses
to $F_0=e\sum_i(1-p_i)S_i$ with all $1-p_i>0$.
The wall contact contributes a scalar at this order.
As in [the spectator argument](../d4_domain_reader_20261219/SPECTATOR.md),
the even path $F_0$ is gapped with a unique ground
vector in the spectator factor. Let $\pi$ retain
this vector on every tape. The active factor has
dimension $2^{n/2}$ per tape, and $\pi$ has definite
spectator parity separately in each cell.

## The additional second-order terms are scalar

Let $P$ project to the chosen walls and all path
ground multiplets before applying $\pi$, and use
the reduced inverse on $1-P$. The wall-wall return
on $\pi P$ is already calculated in [the signed
argument](SIGNED.md#why-the-exterior-term-is-harmless-at-this-order).
Only returns involving at least one $F$ remain.
A single $F$ can excite just one path and no wall.
Thus the only wall-contact parts that can pair with
it are the diagonal wall element, with the other
path on the ground space. This is a real combination
of end positions and their turns at the excited path,
since the diagonal element has no exterior term.

On one path, let $P_0$ be the ground projection
and $R_0$ the inverse of the energy above ground
on its excited complement, zero on the ground.
For any two position projectors, or a position
projector and either terminal turn with its position
projector, the sum
$$
                P_0(A R_0 B+B R_0 A)P_0
$$
is scalar there. Indeed arbitrary small real
coefficients of these fields preserve the multiplicity
by the [two extra generators](../d4_domain_reader_20261219/PAYLOAD.md#two-extra-clifford-generators)
and [asymmetric recursion](../d4_domain_reader_20261219/ASYMMETRIC.md#why-the-payload-calculation-survives).
This applies to internal scalar position shifts as well,
which only change the local spectral parameter. Polarize
the scalar second-order operator. The identity in place
of either projector gives zero.

A mixed return with one $F$ has this symmetric contraction
times the real expectation of $S_i$ on the chosen
spectator vector, since $S_i$ commutes through all
path factors involved. For two $F$ insertions the
spectator coefficients $\langle S_i S_j\rangle$
are real and symmetric as well. To see this, represent
the $n$ spectator Majoranas by ordinary Jordan–Wigner
pairs on $n/2$ spins, real X strings alternating with
imaginary Y strings. Complex conjugation fixes every
$S_i$ and therefore fixes the unique ground projection
of $F_0$. Both the expectation and its adjoint are
equal. The $F,F$ term thus reduces to a sum of
symmetric position contractions. These calculations
prove the scalar claim without discarding an
antisymmetric response to noncommuting spectator
operators.

All these projections are in finite dimension on
a fixed ring. After eliminating the order-one gap,
the second-order coupling to the other spectator
states is $O_L(\lambda^2)$ across their order-$\lambda$
gap, costing $O_L(\lambda^3)$. This gives the same
active bilinear with the earlier spectator schedule.

## Checks

Codex GPT-6, 2026-12-19. No independent review.
With NumPy and [python-flint](requirements.txt)
run `python3 early.py` here in about one second.
The [matrix test](early.py) uses the ten-bit walk on
tapes of lengths two, four and six. It resolves the
spectator gap, tests both odd exterior factors, and
checks scalarity of the two extra returns and a
combined position and endpoint response directly on
the retained states. [Output](early.txt).
