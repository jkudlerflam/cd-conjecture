# Local elimination of the four-state high penalty

**[Proved, fixed couplings.]** Consider the [physical
bond](../d4_domain_reader_20261219/JUNCTION.md#physical-bond)
with the [asymmetric walks](README.md#exact-model-and-payload)
and optional group field. Write its sum as
$$
 H=U D+\sqrt{U\lambda}\,W+K+\lambda^2 L_2,\qquad
 W=\sum_i(V_i+V_i^\dagger).
$$
Here $D$ denotes a sum too. Take $0<\lambda\le1$, large
$U$ and all other coefficients fixed. All the radii,
incidences and constants below are independent of
$U,\lambda$ and ring length. Rings may be required to
exceed a fixed length. A local error of size $\rho$ means
a sum with boundedly many bounded-range terms per site of
norm at most $C\rho$. This also bounds their absolute
matrix norms in a product basis, since the supports are fixed.

There is a bounded-depth circuit giving the **exact** form
$$
 \widehat H=U D'+\sqrt{U\lambda}\sum_i R_i+
            K^a+\lambda J^a+\lambda^2 L_2^a+\sum_i A_i+\Delta .
                                                               \tag{1}
$$
Here one part of the circuit has gates within
$C\sqrt{\lambda/U}$ of identity. The remaining gates
commute with every physical wall indicator $I_i=P_{YX,i}$.

* In the resulting product basis the high faults are
  diagonal events $q_j$ of two kinds. Count every run
  of length one and every **isolated** faulty boundary.
  Isolated means both runs have length at least two.
  Diagonalize its test in its two spins, keeping the
  permitted XY states $H_s$ and using $\Omega$ and its
  allowed orthogonal partner as the two zero labels at YX.
  Use disjoint events or separate indices for different kinds.
* $D'$ has bounded local positive pieces. They pay at least
  $c\sum q_j$ locally and their entrywise absolute matrices
  are locally bounded as forms by $C\sum q_j$.
* $K^a,L_2^a$ are bounded local lifts of the regular compression
  of $K,L_2$. Similarly $J^a$ lifts the negative return
  $-|\Omega\rangle\langle\Omega| R(x,y)$ per wall in
  [the joint contact formula](../d4_domain_reader_20261219/JUNCTION.md#reduction).
  Lifts have to agree term by term between locally fault-free
  endpoints in a fixed sufficiently large neighbourhood.
* The bounded $R_i$ require a nearby high fault at **both**
  matrix endpoints. The bounded $A_i$ require one at **at
  least one** endpoint. The remaining $\Delta$ has local size
  $\sqrt{\lambda/U}$. Terms indexed by $i$ here and below
  allow a bounded number of pieces at the same center.

Consequently for any such lifts, as quadratic forms,
$$
 \widehat H\ge K^a+\lambda J^a+\lambda^2 L_2^a
        +c U\sum_j q_j-C(\sqrt{\lambda/U}+1/U)L.                \tag{2}
$$
Compression to an entirely fault-free subspace has just the
stated lifts and the compressed $\Delta$. A local version
with matrix control is given below. In particular none of
these estimates presumes that physical configurations with
regular groups span an invariant subspace.

## The small circuit

Before changing spin labels, let $P_i$ impose regular groups
and the kernels of isolated tests around bond $i$. For
example forbid singleton centers and impose all isolated tests
whose start lies within ten sites of $i$, using neighbours to
decide isolation. These projectors commute with all high terms.
In each group pattern the isolated tests are disjoint from all
other tests. Put $Y_i=V_i P_i$. The reverse part of $W_i$
vanishes on this input space.

For $Y_i$ to act, the input has YYXX around the center.
After the swap it has YXYX. Take the inverse of the high
sum on the three central bonds **and** the exterior touching
XY heads if present. It is invertible by the singleton gap.
Apply that inverse to $Y_i$ to obtain $Z_i$, zero off these
inputs. This definition is strictly local, including its
test buffers. Indeed a touched outer spin on an exterior
head has a same-group neighbour farther out by regularity.
Where there is no head the corresponding exterior bond
has equal groups and the inverse never acts beyond it.
All untouched tests commute through this map. The central
input tests and any touched heads annihilate $P_i$. Hence
$$
                [D,Z_i]=Y_i
$$
on the full space. This uses only the displayed local
inverse, even for inputs with arbitrary distant faults.

Use a product of gates $\exp(\sqrt{\lambda/U}\,S_i)$ with
$S_i=Z_i-Z_i^\dagger$, conjugating $H$ on the left by this
product and on the right by its adjoint. Colour the centers
so gates within a colour have disjoint support, with a fixed
number of colours greater than the degree of the exclusion
graph. Use increasing colours. This has bounded light cones
and allows greedy completion near any cut. Taylor expand the
conjugated high terms through second order, the source
through first and the rest through zeroth. The remainder
has the claimed local size by the bounded number of gates
in each cone. At order $\sqrt{U\lambda}$ one obtains
$$
         R_i=W_i-Y_i-Y_i^\dagger .
$$
It annihilates fault-free neighbourhoods on either side,
since $Z_i^\dagger$ and $Y_i^\dagger$ need singleton runs.

At order $\lambda$ the terms are $[S_i,W_j]$, the
same-center $\tfrac12[S_i,[S_i,D]]$, and ordered distinct
$[S_i,[S_j,D]]$ according to the schedule. Between local
regular endpoints all distinct-center terms vanish. A
forward swap ends with a forbidden XY, so a return must
use a reverse swap. Both singleton runs in YXYX must
disappear. The only XY reverse swap doing this is the
middle one. If the inverse is on the returning side,
its input group pattern is likewise fixed. This also
covers insertions of $Y_j+Y_j^\dagger=-[S_j,D]$.
At the same center the first commutator gives minus
twice $Y_i^\dagger Z_i$ on the good block and the second
gives back one copy. The inverse evaluation is precisely
the joint contact calculation. This proves the regular
entries of (1), for every schedule.

## Spin labels and local payments

Now diagonalize isolated tests as above by group-controlled
two-spin gates. The controls depend only on groups, which
these gates preserve. All selected targets are disjoint,
so a fixed-depth product works. At each singleton the two
adjacent tests have sum at least $(1-1/\sqrt2)/2$ there
by the anticommuting Pauli argument, using $T\ge I/2$.
Allocate half of each nonisolated test to each incident
singleton, retaining any unused half as a positive piece.
Thus each singleton receives a bounded positive term with
a fixed gap. Each isolated faulty label costs at least
$1/2$. In every case the matrix is supported on the
corresponding group condition or faulty label. This proves
both local estimates on $D'$. The local spin change just
expresses the lifts and faults in these new labels.

For clarity, put $Q_i$ equal to the diagonal event of any
high fault in the fixed buffer for a residual piece.
The absolute matrix of $R_i$ is bounded in form by $C Q_i$.
For $A_i$ it is bounded for nonnegative vectors $v$ by
$$
 C\left(\|Q_i v\|^2+\|Q_i v\|\|v\|\right)
 \le \gamma U\langle v,Q_i v\rangle+C_\gamma U^{-1}\|v\|^2
$$
for large $U$ and any fixed $\gamma>0$. The same bounds
control negative expectations by taking absolute amplitudes.
Divide the positive high pieces into a bounded number of
fractions. Give a small fixed fraction of every nearby price
to each incident residual and retain half at its own center.
Since $Q_i\le\sum_{j\ {\rm nearby}}q_j$, choosing $\gamma$
small pays all residuals locally. This proves (2).
The grouped pieces with donated prices have individual lower
bounds $-C/U$ and entrywise bounds by $C/U$ plus nearby
$C U q_j$. The retained pieces still pay $c U q_j$.
This reasoning continues to hold after bounded-depth local
unitaries preserving every fault event and commuting with
$D'$ termwise. Such gates just enlarge the buffers by a
constant. For the residual estimates only preservation of
faults and bounded support are needed.

Codex GPT-6, 2026-12-19. Analytic argument. No independent review.
