# Leading free charge eight on four physical states

**[Proved with a computer-assisted example.]** With exactly
four microscopic letters and a one-site translation-invariant
Hermitian nearest-neighbour bond, an unrestricted fixed-ring
reduction selects sixteen bits in twenty sites. The infinite
leading free band has Virasoro charges $c_L=c_R=8$.

Use [the two-route endpoint bond](SEVEN.md#specification),
now taking **all four** ratios $h_{00},h_{11},m,v$
from the sixteen-bit row of [CASES](large.py) in that
order. They are exact decimal strings with 85 places.
Keep $h_{01}=h_{10}=1$, $q=\sqrt{44v/5}$, $e=1$ and zero
group field. Use $\mu=3.0322$ and comparison slope
$s=0.0031$. On each fixed ring $20J$, $J\ge3$, take
$U\to\infty$, then $g_w\to\infty$, then
$\lambda\downarrow0$. This finite member keeps 22
reversible pairs, eight generic diagonal positions,
the same nine controls and the high coefficient hierarchy.
Its walk entries have magnitude ratio below 2.71.
No unbounded growth or fixed-coupling infrared claim follows.

## Shortening the spacing test

For any positive target $n$, real walk with no group field,
and [terminal fee](CONTACT.md) $v\ge0$, the energy excluding
the wall price satisfies
$$
     E_k\ \ge\ E_n-v-2\|h\|_F(1-\cos(\pi/(n+2)))
                      \qquad(k\ge0).
$$
To prove it, drop the positive endpoint potentials on
the $k$-bit path. Use scalar windows of $n+1$ vertices
on the head coordinate, with values
$\sqrt{2/(n+2)}\sin(\pi j/(n+2))$, $1\le j\le n+1$,
and zero elsewhere. For a normalized vector, multiply it
by each integer translate. The squared norms sum to one.
On any single window, the bare walk is a compression
of the bare $n$-bit walk tensored with spectators. In
the physical basis each edge touches just the species
and the crossed bit, so one can leave external bits idle,
pad missing bits and extend the amplitudes by zero. The
bare bottom at $n$ is at least $E_n-v$, since the two
terminal costs have disjoint supports at $n>0$.

In the sum of window energies the mass is unchanged.
Every edge receives the overlap of adjacent windows,
$\cos(\pi/(n+2))$, by the sine recursion. The forward
hop has norm at most $\|h\|_F$ by the species block
norms and disjoint output positions. Adding its adjoint
and restoring the endpoint potentials proves the bound.

## Checks

The [verifier](large.py) checks strict spacing on
every other length below 39 by rational pivots, then
uses the bound above for all remaining lengths.
It encloses $E_{16}$ near $-3.0942960194209$ and
the [inner Pfaffian coefficient norm](FAMILY.md#a-sufficient-test-for-complete-crossing)
between 0.00019175 and 0.00019176. The [quadratic return](CONTACT.md)
thus has eight simple unit roots, each giving two
momenta with a pair of opposite nonzero slopes.
The [absolute speeds](SPEEDS.md) in the $\lambda^2$
coefficient, per cell momentum, lie between
$1.1232\,10^{-94}$ and $1.3379\,10^{-94}$. Their
ratio is between 1.1910 and 1.1911.

Run `python3 large.py` here with python-flint 0.9.0 and
assertions enabled, about three seconds with 3200-bit balls.
In the [coefficient search](SEVEN.md#proof-and-checks)
I continued the first three equations in $h_{00}$.
The fourth residual changed sign between 0.36 and 0.38,
allowing simultaneous refinement of the four ratios.
Only the final rounded point is used in the proof.

Codex GPT-6, 2026-12-19. No independent review.
