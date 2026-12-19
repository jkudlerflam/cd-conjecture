# A neutral walker and a moving two-state memory on four letters

## Claim

**[Proved, direct-bond classification and unrestricted fixed-ring
high limit.]** At microscopic $d=4$ consider the domain encoding with
two qubits of labels, one in group X and one in group Y. Keep three
states of an XY boundary, separated into one neutral state and a
two-dimensional active space. A direct right shift sends a boundary
and a Y bit to an X bit and the new boundary. Suppose it preserves
the two sectors separately and each step is proportional to a
unitary on its entire sector, with nonzero proportionality constants.

Then, in suitable group and boundary bases,

* the neutral state is maximally entangled and its step is a
  complex Hadamard matrix times a scalar,
* the two active basis states are products. Each step writes the
  old species into the X bit, takes the new species from the Y bit
  and supplies a diagonal phase. Its speed in hopping units is
  exactly $\sqrt2$ times the neutral hopping magnitude.

This is attainable. A [single Hermitian nearest-neighbour
bond](#an-explicit-physical-chain) with one-site translation invariance
selects a neutral ground path of any desired length $n\ge2$ and
leaves all $n$ data bits free. Both active species move at finite
energy. The complete direct walk has a bounded-depth gate
description, obstructing a Clifford string read of the type in the
[four-state relay](../d4_relay_20261219/README.md). The
[previous obstruction](../d4_domain_reader_20261219/NEUTRAL.md)
was specific to a prescribed read table and also covers nonunitary
steps. Here we classify the entire unitary case. We do not assign
a Virasoro charge to the degenerate ground space.

## Rigidity of the direct shift

Use matrices to write normalized XY states
$c=\sum_{ij}c_{ij}|X_iY_j\rangle$. Let $N$ be the neutral
matrix. The direct amplitude from $c$ into $b$, as a matrix on
the bits, has precisely the form
$$
                        T_{bc}=A_c\bar b+c B_b .                 \tag{1}
$$
Here $\bar b$ means entrywise conjugation. The left bond can
take $c$ into XX with amplitudes $A_c$, leaving the incoming
Y bit fixed. The right bond takes YY to $b$, with amplitudes
$B_b$, leaving the first X bit fixed. These are the only
bonds touching the site whose group changes. Both maps are
arbitrary, respectively linear and conjugate linear on allowed
states, since the reversed moves just use the adjoints.

First $N$ must be invertible. Otherwise take $N=|0\rangle
\langle0|$. In $T_{bN}=0$ for every active $b$, the second row
of $A_N$ kills every $\bar b$. If that row is nonzero, the two
active states have a common one-dimensional column space, hence
span all matrices with image on that line. Likewise from
$T_{Nc}=0$ a nonzero second column of $B_N$ would force a
common row space. Both cannot happen since the active space
has dimension two. Thus either the second row of $A_N$ or
the second column of $B_N$ vanishes. In either case $A_N\bar N+N B_N$
has rank at most one, a contradiction.

Consequently the vanishing mixed blocks give the exact rule
$$
       T_{NN}=N D\bar N,\qquad T_{bc}=-cD\bar b,\qquad
       D=N^{-1}A_N+B_N\bar N^{-1}                              \tag{2}
$$
for active $b,c$. The matrix $D$ is invertible. Conversely any
such rule is realized by $A_N=0$, $B_N=D\bar N$,
$A_c=-cD$, $B_b=0$ on active indices.

There is a product state in the active space by the homogeneous
quadratic determinant in two variables over the complex numbers.
Use group bases making it $c_0=|0\rangle\langle0|$. For this
input the outgoing X bit is always 0. As the incoming bit varies,
the output fills both active species with this bit by unitarity.
For an orthogonal active input $c_1$ the X bit must therefore
always be 1. Equation (2) forces the first row of $c_1$ to be
zero. Indeed a nonzero row multiplied by $D$ would annihilate
both $\bar b$, forcing all active matrices to have image on
the first axis. Orthogonality to both would make $N$ singular.

Thus $c_1=|1\rangle v^t$ with $v$ a unit vector. For the
$c_0$ input the two rows on the incoming bit that yield the
two output species are proportional to $(1,0)$ and $\bar v^t$.
They must be orthogonal and nonzero, so $v$ is along the second
axis. Relabel the Y basis by a flip. Absorbing phases, we have
$$
      c_s=|s\rangle\langle1-s|,\quad N=\operatorname{diag}(a,b),
                \qquad a,b>0,\quad a^2+b^2=1 .
$$
The active step now reads
$$
         |s,x\rangle\longmapsto
                  -D_{1-s,1-x}|s,1-x\rangle.                    \tag{3}
$$
All four magnitudes must equal a common $\rho>0$. The two
column norms of $N D\bar N$ are $\rho a,\rho b$. Equality
forces $a=b=1/\sqrt2$, and orthogonality makes $D/\rho$
a complex Hadamard matrix (unit entry magnitudes and orthogonal
columns). This proves the classification, including the ratio.

## Why the memory stays local

Keep the $n+1$ index slots in their spatial order. At a forward
step the old memory slot becomes an ordinary bit and the next
bit becomes the memory. The normalized step (3) is a diagonal
gate on these slots followed by a bit flip on the second.
Through any succession of forward steps push all flips to the
end, permuting the phases of any gate they pass. The remaining
diagonal gates commute and have depth at most two by edge
colouring. This also gives a bounded-depth inverse.

In particular after gauging the hops to identity from the left,
a stationary species read at position $j$ can act only on slots
$j-1,j$, omitting the first at $j=0$. The inverse gauge from
the right gives $j,j+1$ instead. Disjoint nonzero reads of
this form commute and have nonzero product. They cannot form
an anticommuting list through the tape. This obstruction
allows an arbitrary choice of species read at each position.
General nonunitary active hops, transitions between sectors and
virtual intermediate states lie outside the classification.

## An explicit physical chain

Take orthogonal physical letters $X_0,X_1,Y_0,Y_1$ and the
above $c_s,N$ with $a=b=1/\sqrt2$. Use the states
$$
 Q=(X_0Y_0-X_1Y_1)/\sqrt2,\qquad
 \Omega=(Y_0X_0+Y_1X_1)/\sqrt2 .
$$
Write $P_v=|v\rangle\langle v|$ for a state and $P_{YX}$
for the entire YX sector. Put
$$
 H_2=\frac1{\sqrt2}\begin{pmatrix}1&1\\1&-1\end{pmatrix},
 \quad D=-2H_2,\qquad
 V=-\sum_{s,i}(c_sD)_{si}|X_sX_i\rangle\langle c_s|
       +\sum_{i,x}(D/\sqrt2)_{ix}|N\rangle\langle Y_iY_x|.
$$
The physical bond is
$$
 U(P_Q+P_{YX}-P_\Omega)+\mu P_{YX}
             +3(P_{c_0}+P_{c_1})+V+V^\dagger.                  \tag{4}
$$
In matrix units this uses fourteen reversible pairs and
eight diagonal positions for general prices. After fixing
the walk scale and the active price as displayed, the
controls are $U,\mu$. The $U/2$ exchange and a $1/\sqrt2$
walk that changes both letters survive additive constants,
telescoping differences and a common energy scale in
ratio $U/\sqrt2$. The large hierarchy is a cost.

Take $U\to\infty$ on each fixed ring with at least five
sites. The high kernel has every YX wall fixed in $\Omega$
and every XY in the three allowed states. A length-one
group run cannot occur. One site of a required pure Bell
wall would enter the adjacent XY test with maximally mixed
index independent of the other site, giving expectation
$1/4$ of $P_Q$. On every remaining pattern all boundary
tests are disjoint. Ordinary finite-matrix Schur reduction
gives compression of the bounded terms with $O_L(U^{-1})$
error. This includes the uniform groups.

As in the [two-state domain path](../d4_domain_reader_20261219/README.md#path-identification),
the only allowed group changes shift XY through one free
bit. For example $YY\to XY$ with a preceding Y would
leave a singleton X, and $XY\to XX$ consuming the last
free boundary Y next to a wall would leave a singleton Y.
The reverse argument holds toward the left. Thus successive
YX walls delimit independent paths, with $k$ free bits,
$k+1$ positions and $k+4$ physical sites per cell.
No step acts on a wall.

Equation (2) now gives neutral step $-H_2$ and (3) gives
active step magnitude $\sqrt2$. Undo each normalized hop
by a successive change of basis along the open path.
The lowest path energies excluding the wall are
$$
       -f_k,\qquad 3-\sqrt2 f_k,\qquad
                f_k=2\cos(\pi/(k+2)),
$$
with multiplicities $2^k$ and $2^{k+1}$ respectively.
The latter minimum is positive. All uniform group energies
are zero in the limit.

For any $n\ge2$ put
$$
 s=(f_{n+1}-f_{n-1})/2,\quad
 r=(2f_n-f_{n-1}-f_{n+1})/2,\quad
 \mu=f_n-(n+4)s .
$$
Strict increase and strict concavity on $k\ge0$ give
$s,r>0$ and
$\mu-f_k+(k+4)s\ge r|k-n|$. There is also a price
window, since changing $\mu$ by less than $(n+4)r$
in absolute value just shifts the supporting slope by
less than $r$. Therefore on $L=(n+4)J$ sites, $J\ge1$,
the entire limiting ground space consists of the neutral
ground orbitals in the $n+4$ translates, with dimension
$(n+4)2^{nJ}$. The separation from other levels is
uniform in compatible size at fixed $n$ in this
compression. This last assertion follows from the
separator, the uniform group cost $sL$, the active price
and the fixed next orbital gap at $n$.

## Checks

Run `python3 transport.py` with NumPy, about a second.
The [script](transport.py) builds the literal bond, checks
the direct blocks and both normalized transports, and
compares all compressed shift matrices to independent
scalar paths for up to six data bits. It also checks the
high constraint on both singleton orientations and the
price margin. [Output](transport.txt).
Codex GPT-6, 2026-12-19. No independent review.

The [sharp error estimate](ERROR.md) doubles the uniform
lower bound for the original read table, even allowing
arbitrary neutral motion and mixing errors. A maximally
entangled neutral label incurs an additional factor $2/\sqrt3$.

The [virtual wall extension](VIRTUAL.md) permits two
additional paths through temporary singleton runs.
A uniform spectator cost still precludes a decoupled
unitary neutral hop together with the full read table
for this class, including limits of singular encodings.

The [full-source theorem](ALL_SOURCES.md) extends the
tradeoff to every square-root-order bond leaving all
regular states degenerate in the pure-wall hierarchy,
including interference through the wrong head.

For [simultaneous high penalties](SIMULTANEOUS.md) a
separate test handles every Bell penalty ratio uniformly
and generic unequal tests at fixed parameters. There the
entire missing part of the read has a spectator cost.
