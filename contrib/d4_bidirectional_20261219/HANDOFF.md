# Two coherent ways to move a wall between mobile readers

**[Proved, unrestricted fixed-ring reduction.]**
Use [the two-site run hop](README.md) on the
[four-state reader](../d4_domain_reader_20261219/README.md).
One can move a wall one step by a process that
requires the left head to touch it or by a second
process requiring the right head to touch it. The
two amplitudes add coherently with relative phase
$i$. This allows an interference term outside the
[ordinary one-bit shift](../d4_domain_reader_20261219/SHIFT.md).
Here we derive the physical rule and the precise
two-cell operator to test.

## Physical rule

Use the original X,Y groups, $H_s=X_sY_{1-s}$
and $W_a=Y_{\widetilde a}X_{\widetilde{1-a}}$,
with tilde denoting the Hadamard basis. Pauli
matrices act on the bits in their original bases.
Take
$$
 \begin{aligned}
  D &= P_{XY}(I+Z\otimes Z)/2+
                  P_{YX}(I+X\otimes X)/2,\\
  \Omega &= (e^{i\pi/4} W_0+e^{-i\pi/4}W_1)/\sqrt2,\\
  M &= |Y_{\widetilde0}X_{\widetilde0}\rangle\langle H_0|
         +\sqrt2 (|X_0Y_0\rangle+i|X_1Y_1\rangle)
                                      \langle Y_0X_0| .
 \end{aligned}
$$
On every bond take
$$
 \begin{aligned}
   &U D+\sqrt{U\lambda}(M+M^\dagger)
    +g_w P_{YX}(I+Z\otimes Y)/2+\mu P_{YX}\\
   &\qquad +K_{\rm walk}+m Z_c
      -e\lambda^{3/2}(P_{XX}+P_{YY})(X\otimes Y).
 \end{aligned}
$$
Use $e>0$ and the [original real walk](../d4_domain_reader_20261219/README.md#physical-interaction)
with ordinary strength $w>0$ and read $g>0$.
As usual $mZ_c$ has values $m,-m$ on the heads,
zero elsewhere. First take $U\to\infty$ at fixed
$\lambda,g_w>0$, then $g_w\to\infty$, then
$\lambda\downarrow0$ at fixed ring length. There
are 22 reversible pairs in the literal basis.
Four are high and pinning flips, six are swaps,
eight are the walk and four are the spectator.
There are eight generic diagonal positions with
these conventions. After fixing $w=1$ there
are seven controls $g,m,\mu,e,U,g_w,\lambda$.
The ratio $U/(2w)$ of the high exchange to an
ordinary hop changing both labels survives
gradients, constants and rescaling.

The first limit uses the same group kernel as
[the two-way calculation](README.md) by applying
a Hadamard within group Y. The second pins each
wall to $\Omega$, the unique allowed vector with
$Z\otimes Y=-1$ there. In the order-$\lambda$
return it is enough to know the source on
endpoint inputs with these pins, since both ends
of the inverse are compressed. In particular
$\langle Y_0X_0|\Omega\rangle=1/2$. The two
emitted columns are the normalized wrong states
$|Y_{\widetilde0}X_{\widetilde0}\rangle$ and
$(|X_0Y_0\rangle+i|X_1Y_1\rangle)/\sqrt2$.
They obey [the data tests](CLASSES.md#conditions).

Thus the same-bond return at each mixed bond
is minus $\lambda$ times $3/4,7/11,15/26$ for
zero, one or two neighboring runs of length two.
Multiply by the species-zero projector at a head
and by one at a pinned wall. In particular these
returns preserve wall positions.

## Extension and deletion

Write $J_R^k$ for extending a $k$-bit path at
its **right** end by the fixed bit $|1\rangle$,
keeping position and species. The added bit is
still on the Y side of the head. Write $J_L^k$
for extending on the **left** by $|0\rangle$,
raising the position by one and keeping species.
These are isometries on the physical path before
any prefix gauge. The extra extensions below are
only defined on the indicated endpoints and
vanish on the other positions.
$$
 \begin{aligned}
 F_R^k &: (k,s;x)\longmapsto(k+1,0;x\,s),\\
 F_L^k &: (0,s;x)\longmapsto(0,0;(1-s)\,x).
 \end{aligned}
$$
Here $x$ is the ordered string of data bits.
For lengths $d,e'$ on the left and right of a
wall with $e'>0$, its right shift has coefficient
$-2\sqrt2\lambda/11$ multiplying
$$
     S_{d,e'}=F_R^d\otimes(J_L^{e'-1})^\dagger
                     + i J_R^d\otimes(F_L^{e'-1})^\dagger .     \tag{5}
$$
The reverse rule is the adjoint.

To check (5), work temporarily in the basis of
[the general hop](CLASSES.md#moving-the-run).
Write $f_j=|j,\widetilde j\rangle$ and $z_j=(-1)^j$.
For a Y dimer the two central columns in the
bra and ket of the five-site inverse are $f_0$
and $(f_0+i f_1)/\sqrt2$. Substitution in
$(4I-T)(6I+R)/33$ gives the earlier positive
inverse amplitude $2\sqrt2/11$ times
$e^{-i\pi z_b/4}$ for incoming X bit $\widetilde b$.
The new wall label is $1-b$. Contracting against
$\Omega$ leaves equal coefficients $1/\sqrt2$,
hence the bra of the physical bit $0$. The old
head index $s$ becomes the new X data bit and
the new head index is zero. For an X dimer the
columns exchange roles. The inverse factor is
$e^{i\pi z_a/4}$ on the original wall index $a$.
Contracting against its input amplitude leaves
$i z_a/\sqrt2$ on the outgoing Y bit
$\widetilde a$ in the original physical basis.
This produces $i|1\rangle$. The old right head
must have species zero and the first Y bit $b$
sets the new species to $1-b$. These are the
two terms of (5).
## Return at fixed tape length

Assume strict spacing at even $n\ge2$, $L=(n+4)J$
with $J\ge3$, as in the
[original payload](../d4_domain_reader_20261219/PAYLOAD.md).
Use its isolated path ground frame of dimension
$2^n$, with energy $E_n$. Let $K_k$ denote the
price-free path at length $k$. After subtracting
the selected constant, the two relevant positive
denominators are
$$
       G_\pm=K_{n\pm1}\otimes I+
                  I\otimes K_{n\mp1}-2E_n I.
$$
Positivity follows by comparing both lengths
to the strictly supporting spacing line. A shift
and return must be at the same wall to preserve
a selected translate. Put
$S_+=S_{n,n}$ and $S_-=S_{n-1,n+1}^\dagger$.

The same-bond prices restrict to a scalar at
order $\lambda$. Indeed the head has positive
tape length so at most one of its endpoints
is reached. A species-zero test there is a
scalar plus $Z_c$ on that position. The wall
price is a function of the two neighboring
terminal position projectors. Each one-cell
factor compresses to a scalar on the ground
frame. At second order these prices by themselves
also give just scalars. For only one excited
cell all other factors compress to scalars,
and the remaining combination of terminal
positions and masses has scalar second order
by the [Clifford recursion](../d4_domain_reader_20261219/PAYLOAD.md#two-extra-clifford-generators).
For two excited cells only the same joint wall
position test can enter twice, with scalar
diagonal contractions. Prices cannot pair with
a single shift since they preserve the groups.

The order-$\lambda^{3/2}$ term selects the
[open beta ground state](../d4_domain_reader_20261219/SPECTATOR.md).
Here a same-group Pauli product touching a
head compresses to zero by the flipped head
bit, and one touching the pinned wall does so
by its maximally mixed one-site marginal. The
remaining coefficient at order $\lambda^2$ is
therefore, up to a scalar, the compression of
$$
             -\frac8{121}\sum_{\rm walls}
               (S_+^\dagger G_+^{-1}S_+
                   + S_-^\dagger G_-^{-1}S_-)                  \tag{6}
$$
to path ground frames and these beta states.
This uses ordinary fixed-size perturbation
theory. An insertion of the spectator through
a path excitation costs at least order
$\lambda^{5/2}$, as does a pair of order-two
insertions through the spectator gap.

## Checks

Run `python3 handoff.py` here with NumPy, under
one second. The [test](handoff.py) checks the
wall pin and both entire directed hop blocks
by direct five-site inversions.

Codex GPT-6, 2026-12-19. No independent review.
