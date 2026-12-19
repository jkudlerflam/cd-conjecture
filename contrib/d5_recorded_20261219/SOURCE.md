# The marker, release and recorded inverse

**[Proved, fixed ring.]** Continue [the two high
eliminations](README.md) on $L\ge 12$. Use $0<t<1/10$,
$M\ge1$, $z=M^3$. Thus $J_z$ can be replaced by its limit
$J_\infty$ at error $O_L(M^{-3})$ in norm. We keep $R$
at its actual $z$. Set
$$
 j=\sqrt2,\quad d_*={t^2+t^4\over16},\quad
 \mu_1=t^2+2j^2/7,\qquad D_*=(8+2t)d_*+6j^2/49.
$$
Use $K$ in (1) given by
$$
\begin{aligned}
 K_{\rm f}={}&3(N_C-N_{AW}-N_{WB})+2(N_{WW}-N_{AW})\\
 &+H_{\rm hop}+j[T(1A,1W)+T(B0,W0)],\\
 K={}&K_{\rm f}+M^{-1}\mu_1 N_{WW}
                 +M^{-2}[(\nu-D_*)N_{WW}-u_\beta\sum_i X_i Y_{i+1}].
\end{aligned}                                                   \tag{3}
$$
Here $N_C=N_A+N_B$, $X,Y$ in the last line are Pauli
matrices extended by zero off the two bits and
$H_{\rm hop}$ is exactly [table (1)](../edge_readout_20261219/README.md#specification)
with $w=t,g=1$, plus the adjoints. The real numbers
$\nu,u_\beta$ are fixed at this stage.

The order-one kernel consists of bits and intact markers
$AWWB$ with at least two bits between consecutive markers.
At order $M^{-1}$ each marker acquires a required bit on
each side, giving the six-letter tile $1AWWB0$. Call the
remaining bits between tiles a tape. Empty tapes are allowed.
The spectrum remaining near zero, multiplied by $M^2$,
tends as $M\to\infty$ to the spectrum of the following
operator, with one part per tile layout.
For two or more tiles sum over markers
$$
 \nu + t d_* ([d=0]+[e=0])
 -\sum_{s,q} W_{sq}\,S_{sq}^\dagger
       (K_L(d)\otimes I+I\otimes K_R(e))^{-1} S_{sq},            \tag{4}
$$
and add $-u_\beta\sum XY$ on the internal tape edges.
Here $d,e$ are the preceding and following tape lengths,
$S$ the insertion in [the edge return](../edge_readout_20261219/README.md),
and each leg has scalar diagonal 4 and the same hops.
The endpoint costs at positions $(0,\text{length})$ are
$(t,2t)$ on the left and $(0,t)$ on the right. Add $tX$
on the species at left position 0 and $tY$ on the species
at the last right position. Both endpoint costs apply
to an empty tape. The weights in A,B order are
$$
 W={t^2\over16}
    \begin{pmatrix}(1+t^2)^2&4t^2\\4t^2&(1+t^2)^2\end{pmatrix}. \tag{5}
$$
With one tile replace the inverse return by the bounded
one specified below. With no tile only the bit term remains.

## An order-one gap

Write $Z=F+R$, $Q=1-P$ on the regular space,
$A=K_{\rm f}+G+2tJ_\infty$ and $B=Q Z^{-1} Q$, with
the inverse on $Q$. Then $0\le B\le Q F^{-1} Q\le Q$.
The order-one operator on $P$ is
$$
                  K_* = P(A-L_1 B L_1)P .
$$
Indeed $P L_1 P=0$. A regular AW at a contact requires
an exterior B following W and a bit before A, giving a
singleton AWB. The order-one diagonal of $K_{\rm f}$
on $P$ counts three per free C and two per bare WW.
The $j$ moves change W parity and the surviving walks
move only a free head through a bit. A moved intact
guard would leave just one C flank. The hops have absolute
row sum at most $2(1+t)$ per free C.

From $P$ the only possible $L_1$ move is $s1B\to AWB$
with a bit before $s\in C$. A possible input $1WB$
would already have a singleton. Both species in $s1B$
are free. The image has a unique singleton and thus at
most the two species preimages of modulus $2\sqrt t$.
Cauchy gives $P L_1 B L_1 P\le8t$ times the free C count.
The other contacts are positive. This gives at least
$1-10t$ per free head and two per bare wall. On words
without either, every one-bit separation gives $B0A$
or $B1A$ and costs $t$ from $G$. Neither species can turn
there since its new orientation is forbidden against W.
Changing the W count by one leaves $P$. Hence this last
space is invariant, with the exact kernel stated above,
denoted $P_0$. In fact $A P_0=L_1 P_0=0$ **except**
for the walks and $j$ moves from $P_0$ to $Q$ in $A$.

## All first returns

A neutral word in $P_0$ contributes one set of alternatives
per side. For correctly chosen bits the table lists the
changed tile, the signed amplitude, the $Z$ eigenvalue and
the diagonal of $A$ on that word. The last column assumes
all other guard bits correct, and $l,r$ indicate an empty
tape on the left or right.
$$
\begin{array}{c|rrl}
 A1WWB0 &t &4&5+2t+tl\\
 B0WWB0 &-1&4/t^2&5+2t+tl\\
 1AWW0B &-t&4&3+tr\\
 1AWW1A &-1&4/t^2&3+tr\\
 1WWWB0 &j&7&4\\
 1AWWW0 &j&7&2
\end{array}                                                     \tag{6}
$$
On a single correct side with the opposite guard bit wrong,
retain the actual opposite bit. The first two columns are
unchanged. The triple has one C flank and no record trigger.
For a wrong left bit there is no $j$ move, and the two
walks give $A0WWB,B1WWB$. The first can mix under $Z$
only with $AW1WB$ by the [two-coordinate rule](GATES.md).
The prefix A forbids outputs with a second adjacent A.
The other word has no trigger there. On the right the
wrong alternatives are $AWW1B,AWW0A$, the first mixing
only with $AW0WB$. There are no triggers at intact markers.

Each inverse column therefore keeps its bad run or pair
of singletons in place. None has AWB, so
$P L_1 B A P_0=0$. A single $A$ returning to $P_0$ must
restore the marker at the bad run. For a half release only
the reverse walk has the required guard species, and for
a triple only the reverse $j$ can do so. Neither pair of
singletons can be repaired by a walk, and changing the W
count by one cannot reach $P$. Contact species changes
cannot restore a missing flank. These tests also exclude
returns at a different marker since separated intact
markers have at least two intervening bits.

Consequently $P_0 A B A P_0$ is diagonal. The gain per
correct side is $t^2/2+j^2/7$ and per wrong side at most
$(1+t^2)/4$ by $B\le QF^{-1}Q$. This proves a gap at
least $1/28$ per wrong bit after adding the $\mu_1$ term.
Write $P_c$ for the kernel with both bits correct.

## The remaining coefficient

For clarity, put $x=M^{-1/2}$. The high inverse at a real
threshold $E=O_L(x^4)$ is
$$
 x^2[B-x B L_1 B+x^2(B L_1 B L_1 B-B A B)+O_L(x^3)] .
$$
The bound is uniform in $z$ since only $B$ enters.
The coupling to $Q$ starts at $x^{-1}L_1+A$. The order-$x$
entry from $P_0$ to $P$ vanishes by the first-return test.
Moreover $L_1 B A P_c=0$ even before compression. In (6)
no AWB, $s1B$ or allowed $1WB$ is present, including the
exterior of an empty tape, which gives $B0s$ or $s1A$.
Thus in the $P_0$ block the $x^3$ coefficient touching
$P_c$ vanishes. The order-$x^2$ coupling from $P_c$ to
$P-P_0$ is $-D$ with
$$
 D=(P-P_0)A B A P_c .
$$
Eliminating $P-P_0$ using its order-one gap now gives
the $x^4$ coefficient on $P_c$
$$
 P_c[(\nu-D_*)N_{WW}-u_\beta\sum XY+A B A B A]P_c
                  -D^\dagger K_*^{-1}D .                       \tag{7}
$$
The remaining wrong-bit block has gap at least
$x^2/28-O_L(x^3)$ and coupling $O_L(x^4)$, costing
$O_L(x^6)$ in the last return. All omitted terms in
(7) before rescaling are $O_L(x^5)$. At each step the
positive eliminated block and inertia compare ordered
eigenvalues at real thresholds. The small cluster count
follows by using thresholds above and below the spectrum
of (7) on this scale. No power-series convergence uniform
in volume is assumed.

### Evaluating (7)

Here are details of the two further local checks on (6).

* To get from one first image to another first image
  of a correctly guarded layout, a single operation must
  keep the sole faulty run. A walk outwards would leave
  an additional bit separating the free head from the
  dimer. A walk on the remaining guard would release the
  wall completely. The $j$ moves shorten a dimer to a
  singleton or change a triple at an end, either reversing
  or leaving an incorrect number of guards. Between two
  left-release rows or two right-release rows one needs
  simultaneous changes of the species and record on the
  same side. Neither pair occurs together in the row $u$,
  or as one hop. Changing a species at a far contact alone
  cannot map between correct images. A $G$ move changing
  the number of W's would have to fill the missing guard
  position with W to make a triple. On the left the free
  species is then still present, on the right the pair
  with the free species starts at the new W position and
  cannot become $1W$ in the required order. Conversely a
  triple in (6) has no active $G$ bond. A change away from
  the fault cannot affect any bit of a correct image via
  a data-only move, since $A$ has none. This leaves just
  the diagonal entries tabulated in (6). The contact on
  the left costs $2t$ for either record, and each free
  species touching a far guard contributes $t$.
  The resulting sum of squared amplitudes times the last
  column divided by squared costs is $D_*+td_*(l+r)$.
* To get instead from (6) to $P-P_0$ one must complete
  a paired release. Changing W parity is impossible for
  a half release and the only parity-changing repair
  of a triple is its reverse. A species change cannot
  remove the remaining guard. A walk on the free species
  that restores a guard gives the original word. The
  two orders of walking the two guards therefore give
  precisely the replacements
  $1AWWB0\to s\,d_s\,WW\,d_q\,q$, with
  $d_A=1,d_B=0$. Multiply the two signed walk entries
  by the sum of the reciprocal costs. The matrix of
  amplitudes for $D$ is
  $$
   \begin{pmatrix}-t(1+t^2)/4&-t^2/2\\
                   t^2/2&t(1+t^2)/4\end{pmatrix}.
  $$

### Propagation

With at least two markers the new bare WW is unique and
immobile. Each intervening tape now has at most one mobile
head. It cannot move through a record bit, which would
give a singly guarded wall or a forbidden orientation.
It cannot cross a far guard bit either, since that would
give adjacent C's. Hops thus act on the original intervening
bits, with every allowed edge given by the physical hop
table. On these words $L_1$ vanishes. The only C-contacts
in $G$ are the far $B0s,q1A$ and the left near $s1W$.
Changing W parity cannot survive and a contact replacing
a data-species pair by a species-data pair would put two
C's next to each other. At the far end of an empty tape
the species is free to turn since it still has a bit on
each side. Thus the two turns and diagonal costs are
exactly those in (4), using $J_\infty$ for $s0W$.
Two free species and one bare WW give the remaining
diagonal eight. This invariant subspace sees no change
of either record. The inverse on it factors as the
inverse of the sum of the two legs. Distinct records
return separately and the release position cannot change.
This squares the amplitudes and proves (4)–(5).

For one marker the return in (7) has bounded norm since
there is just one bare dimer locating the release,
the four replacement maps have norm one and $K_*$ is
gapped on $P-P_0$. For the assertion about layouts even
here, $K_*$ preserves W positions on this source space.
Indeed a nonzero $L_1$ from $P$ introduces AWB with a
bit immediately before A, and a bit after B. No record
trigger meets this singleton. The bare pair is between
bits with no other W nearby or sharing a bit. Its triggers
cancel. Thus $B$ acts on this image by the scalar one,
and only the same singleton can be removed on the return
to $P$. The other compressed terms preserve W positions.
Finally the data-only Pauli term can survive only on
edges interior to the tapes, or on the whole ring when
there are no markers.

## Computation

Run `python3 low.py` with NumPy here, a few seconds.
The [script](low.py) tests the identities at $t=.2$ (the
local identities extend beyond the gap estimate) using
the first inverse at $z=9$ and $J_\infty$ to roundoff.
For 49 two-marker rings it builds the columns through (6)
and scans all one-step outputs for returns to a first
image of any correctly guarded layout. It tests the
wrong-bit support and off-diagonal exclusions separately
on 48 more inputs. [Results](low.txt). Codex (GPT-6),
2026-12-19. No independent review.
