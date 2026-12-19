# No binding through a growing particle count at the tilted resonance

**[Proved.]** Use the effective gas on the line at the
[real resonance](RESONANT_ANGLE.md). For some absolute
$C$ and all sufficiently small $|k|$, the full excess
in count $N\ge1$ obeys
$$
      H_N-N E_1=\mathcal M_c+\sigma\mathcal I,\qquad
                 |\mathcal I[f]|\le C N\mathcal M_c[f].
                                                                    \tag{Y}
$$
As there, $c=\cos 2k$, $\sigma=\sin 2k$. In particular
the bottom equals $NE_1$ for **every** $N$ with
$C N|\sigma|\le1$, including all total momenta in
the lower bound. This also holds if $H$ in the
parametrization of the hopping is increased from $h_c$,
since that adds a positive multiple of $\mathcal D$
to the excess. The assertion of equality is for the
global infimum, by separated packets.

The key cancellation pairs the currents of the two
particles at a contact. Bounding each tagged imaginary
part separately by [(U)](SLIDING.md) would leave a
term on the scale of the pair interaction.

## From second hops to nearest currents

Take a compactly supported vector, in the weakly ordered
$y$ coordinates of (X). Write $W$ and $G=f/W$ as there.
For an oriented edge from $x$ to $y$ put
$$
             J(x,y)=\operatorname{Re}(i\overline{G(y)}G(x)).
$$
A hop of length two always has an allowed intermediate
site. On a path $x,y,z$ the error in replacing $J(x,z)$
by $J(x,y)+J(y,z)$ is bounded by
$|G(y)-G(x)|\,|G(z)-G(y)|$ by subtraction. Apply this
to the imaginary hopping amplitudes $2i,-i$ of
$\mathcal I$. The weights at bounded steps are comparable.
Equation (X) therefore gives
$$
      \mathcal I/2=\sum_{x,i} B_{x,i}J(x,x+e_i)
                              +O(\mathcal M_c),
$$
where the sum runs over allowed forward unit edges and
$$
 B_{x,i}=2W(x)W(x+e_i)-W(x)W(x+2e_i)
                              -W(x-e_i)W(x+e_i).
$$
Use weight zero for forbidden arguments. The variable
$x$ here is a vector of the **weakly** ordered coordinates.

Set $a=x_i-x_{i-1}+1$, $d=x_{i+1}-x_i$ on the edge.
Use infinity for a missing neighbour. The four weights
at offsets $-1,0,1,2$ equal the product $W_*$ of
untouched profiles times
$$
    \omega_{a-1}\omega_{d+2},\
    \omega_a\omega_{d+1},\
    \omega_{a+1}\omega_d,\
    \omega_{a+2}\omega_{d-1}.
$$
Define
$$
     b_j'=2\omega_j\omega_{j+1}
               -\omega_j\omega_{j+2}-\omega_{j-1}\omega_{j+1}
          = d_j\omega_{j+1}-d_{j+2}\omega_j.
$$
These coefficients decay exponentially. Expanding in
the deviations of the two sets of profiles from one,
$$
       B_{x,i}=W_*^2(b_a'+b_d'+O(r^{a+d})).
$$
Indeed with either neighbour removed the displayed
single coefficient is exact. All remaining products
contain a deviation from each side. Missing terms are
zero. The total error after multiplying by currents
is $O(\mathcal M_c)$. The weighted current in modulus
is bounded by a constant times the squared $f$ values
at the endpoints. When both neighbours are present
$a+d$ equals the surrounding triple span plus one.
For any fixed $0<r'<1$ the weighted sum
$$
   \sum_x |f(x)|^2 \sum_{i=1}^{N-2}(r')^{x_{i+2}-x_i}
                                  \le C_{r'}\mathcal M_c[f]
$$
follows by summing the [triple estimate](RESONANT_ANGLE.md#uniform-bounds-at-both-ends)
over spans. This proves the error claim.
## Completing each two-particle path

Fix a weakly ordered spectator list $s$ of length
$N-2$ and write
$$
    g_s(p,q)=G(\operatorname{sort}(s,p,q)),\qquad p\le q,
$$
with $W(s)$ the profile product on the spectator list
only. Let $J_s$ denote the analogous current of $g_s$.
For $j\ge1$ define
$$
 \begin{split}
 L_j(s)=\sum_{p\in\mathbb Z}\big[&
      J_s((p,p+j-1),(p,p+j))\\
                    +{}&J_s((p,p+j),(p+1,p+j))\big].
 \end{split}
$$
We claim that for $N\ge2$
$$
      \mathcal I/2=\sum_s W(s)^2\sum_{j\ge1} b'_j L_j(s)
                                       +O(N\mathcal M_c).        \tag{Z}
$$
For $N=1$ the nearest coefficients already vanish.

First take the $b_a'$ term and erase the moving
coordinate and its left neighbour. They follow the
first edge of $L_a$. For the $b_d'$ term erase it
and its right neighbour. They follow the second edge
of $L_d$. Replace $W_*^2$ by $W(s)^2$ in each.
In the first case $W_*$ still includes the gap
from the left neighbour to its own predecessor,
if present. This factor disappears, and a new
bridging gap may enter the spectator product across
the two deletions. The bridge is at least as long
as that preceding gap. Thus the relative change is
bounded by a constant times $r$ to the power of
that preceding spacing, zero if absent. Multiplication
by $b_a'$ supplies exponential decay in the other
spacing of the same triple. The second case uses
the right neighbour and its successor. The preceding
triple estimate pays for both changes. All ratios
are bounded independent of $N$ since deletion of
two coordinates changes only a bounded number of
profiles.

Conversely each path edge sorts to an allowed unit
edge, even at equal values. If no spectator is in
$[p,p+j]$, the two distinguished coordinates remain
consecutive and the term occurs exactly once in this
correspondence. This includes $j=1$ when the two
distinguished coordinates tie at one endpoint. If
some spectator is in this interval, the three values
are within span $j$, and there is a consecutive
triple there containing the moving value. The errors
from including or omitting these path edges are
bounded by the same triple estimate with an extra
factor $O(N)$. In detail, for a given sorted unit edge,
the changed integer $l\to l+1$ is determined. Choose
the other distinguished value among the remaining
$N-1$ entries and which of the two path steps is used.
These determine $s,p,j$, with repeated choices of a
tied value unnecessary. The spectator weight squared
times the current is bounded by a constant times the
two squared $f$ values. At either endpoint the sum
over the displayed exceptional choices is bounded
by $C N$ times the sum of exponential triple weights
involving the moving index, since $|b'_j|\le C r^j$.
Each triple involves only three indices and there
are at most two oriented incidences per index at
a vertex. This proves (Z), without extending a
wavefunction by zero past any spectator.

## A discrete circulation estimate

The path in $L_j$ is the lower staircase boundary
of the union of unit squares with lower-left corner
$(p,q)$ satisfying $q-p\ge j$. Every square stays
in the half-plane $p\le q$. Sum the oriented
circulations around these squares, cancelling all
internal edges. Compact support removes distant
boundaries and the remaining sum is $L_j$ up to sign.
In a square, subtract the value of $g_s$ at one
corner from the four values without changing the
circulation. Hence the absolute circulation is at
most a constant times the four squared edge differences.
This proves
$$
   |L_j(s)|\le C\sum_{p\le q,\ \text{unit edges in the half-plane}}
                                              |\nabla g_s|^2
$$
uniformly in $j$. Sum with $|b'_j|$ and $W(s)^2$.
Each of these plane edges again sorts to an ordered
edge. For a fixed sorted edge one need only choose
the other distinguished value and the direction
in the plane, so there are at most $2(N-1)$ preimages
over **all** spectator lists. The weights $W(s)^2$
are bounded by $C W(x)^2$ there. Apply (X) to obtain
the claimed bound (Y). All constants are uniform
for $k$ in the neighbourhood of the real resonance.
The form estimate extends by density. On each total
momentum fibre the lower bound follows by continuity
on finitely supported gap tests or by a long
centre-of-mass packet.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
The [chamber check](circulation.py) compares the nearest
and completed path coefficients entry by entry at two
particles, where there are no spectator errors. It also
computes sample generalized norms of the full odd form
relative to the real excess, using zero extension in
the $y$ coordinates through count six. Run
`OPENBLAS_NUM_THREADS=1 python3 circulation.py` with NumPy
and SciPy in a few seconds. [Output](circulation.txt).
These small boxes do not determine the uniform constant.
