# A five-state nearest-neighbour grammar for movable heads and two marker lengths

## Claim and scope

**[Proved, fixed-ring spectral reduction.]** A translation-invariant
Hermitian bond Hamiltonian on the five physical letters $0,1,A,B,W$
can enforce all of the following rules in its low subspace.
Here $D=\{0,1\}$ and $C=\{A,B\}$.

* W is virtual. Maximal C runs in a cyclic word must be isolated A
  or B, the dimer BA or the long marker BBAA. There must be a bit.
* Neither $B0A$ nor $B1A$ is allowed.
* In this compression ordinary nearest-neighbour exchanges of a C
  with a bit move only isolated heads. Both kinds of marker stay put.

The result applies on each periodic ring of length $L\ge5$ to
any additional fixed bounded Hermitian bond interaction $K$
on the four nonvirtual letters. Extend its entries by zero on
bonds containing W. Write $P$ for the word projection above.
In the sequential limits below the lowest $\dim P$ energies are
those of $PKP$ up to vanishing error and their joint projection
converges to $P$. This gives a constraint layer for the
[recorded return](../d4_range3_20261219/README.md) program with
only nearest neighbours. The long marker here has a different
spelling. A choice of dynamical couplings, sector selection
and a Virasoro central charge remain separate problems.

## Physical interaction

Write $N$ for cyclic pattern counts and $T(x,y)$ for the sum
of $|y\rangle\langle x|$ and its adjoint on every bond. Use a
positive parameter $s\downarrow0$ at fixed $R>0$, then take
$R\to\infty$. Put $U=s^{-24}$, $M=s^{-6}$, $N=s^{-5}$,
where the unsubscripted $N$ is a scale. Add the following
terms to $K$:
$$
\begin{aligned}
 &U(N_W-(N_{BW}+N_{WA})/3) +\sqrt{UM}\,T(BA,WW)\\
 &+M\big(N_{BA}/2+(N_{BB}+N_{AA})/8\big)+N N_{AB}\\
 &+\sqrt{UR}\,[T(B0,BW)-T(0A,WA)]
                 +3R(N_{B0}+N_{0A})/2\\
 &+\sqrt{MR/8}\,T(B1,AA)+R(N_{B1}+N_{AA}/2).
\end{aligned}                                                    \tag{1}
$$
There are two free scales after choosing the units of $K$,
four reversible entries and nine distinct diagonal pair counts
plus a site count, before adding $K$. The hierarchy is severe.
Even the ratio of the two entries $BA\leftrightarrow WW$ and
$B1\leftrightarrow AA$, which change both letters, is
$\sqrt{8U/R}$, unaffected by constants, telescoping or
positive rescaling. This is a reduction in alphabet size only.

## First elimination

Every W costs at least $U/3$. On the block containing a W the
other terms have norm $O_{L,R,K}(s^{-15})$, while the outgoing
coupling from words without W has the same bound. At bounded
real spectral parameters the diagonal W inverse therefore gives
the entire self-energy up to $O_{L,R,K}(s^3)$ by the resolvent
identity. One and two W images are disjoint. In the two-W image
the pair can be removed only where it was created. Each BA with
flanks $x,y$ contributes
$$
              -M/(2-([x=B]+[y=A])/3).
$$
The three coefficients are $-1/2,-3/5,-3/4$. Assign a BB ending
at this B and an AA starting at this A to this BA whenever present.
A pair can be assigned at most once. After the counterterms, a
BA with zero or two attachments has zero charge. With just one
it costs $M/40$. Every unassigned BB or AA costs $M/8$.
Call the resulting nonnegative penalty $M F$.

For the single W image only the central zero has changed. Its
amplitude is $\sqrt{UR}([x=B]-[y=A])$ with flanks $x,y$. The
return and the two $3R/2$ terms give exactly $3R N_{B0A}$,
including the cancellation when both conditions hold.

Imposing $F=N_{AB}=0$ gives exactly the listed C runs, with
no restriction yet on the bit between two runs. Indeed, without
AB a run consists of B's followed by A's, and an all-C ring
would be constant with positive $F$. An extra third B or A is
unassigned, while exactly one doubled side has positive charge.
Call this intermediate projection $P_1$.

## Second elimination

The remaining large transition is $T(B1,AA)$. In a regular
word (one in $P_1$) B1 starts on an isolated B. Its left
neighbour is a bit. After changing B1 to AA there is one
unassigned AA, or two if another A follows. In the latter
case that A must have been isolated. A following B can also
give AB, with the smaller cost $N$. The opposite change acts
only at BBAA, producing BBB1 with two unassigned BB's.
Thus every image lies outside $P_1$ with $F=1/8$ or $1/4$.

Every second move returning to $P_1$ reverses the first.
For a new AA run starting after a bit, an unchanged run would
require BB immediately before it. A disjoint move ending there
cannot supply even its last B. In a new AAA the alternate
choice of the last two A's leaves AB. For BBB1 the BBB must
be altered, and the sole intersecting move reverses B1.
These arguments also cover cuts through the periodic join.

The gap for the diagonal inverse on the complement of $P_1$
is at least $\min(M/40,N)$. The perturbation is $O(s^{-3})$
at fixed $L,R,K$, so replacing the high inverse by its diagonal
gives a self-energy error bounded by $O(s^{-9}/N^2)=O(s)$ for sufficiently small $s$.
On the specified images replacing $M F+N N_{AB}$ by $M F$
costs $O(N/M)=O(s)$ in the return. Cross terms with bounded
couplings cost at most $O(s^{-3}/N)$. The second return is
therefore
$$
                  -R N_{B1}+(R/2)N_{B1A}-(R/2)N_{AA}.
$$
Adding the remaining counterterms leaves on $P_1$
$$
          P_1\big[K+3R N_{B0A}+(R/2)N_{B1A}\big]P_1+O_{L,R,K}(s).
$$
Both eliminated blocks are positive at any fixed bounded
threshold for small enough $s$. Inertia gives the corresponding
ordered eigenvalue estimates. The high components vanish by
the block equations (bounds $O(s^9)$ and $O(s^2)$). Finally
the last forbidden count has gap at least $R/2$ outside $P$
in $P_1$. Compression to $P$ has energy and projection errors
$O_{L,K}(1/R)$ in this last step. A threshold above $\|K\|+1$
and below the complement separates the indicated cluster.

## Why ordinary exchanges suffice

Shortening a length-four run by one would leave a forbidden
length three. Growing a length-two run by one gives the same
obstruction. Moving a dimer endpoint outward would leave
$B d A$ with $d\in D$ even if it joined another run. Its
reverse is also impossible. The remaining exchanges preserve
the positions and spellings of both markers. In particular
a single isolated head between two such markers can pass
every bit except the last one adjacent to either marker.
There is no forbidden $B d A$ at those two contacts since
the preceding marker ends in A and the following one starts
in B.

## Checks

Run `python3 check.py` here, about three seconds with the
standard library. The [independent word enumeration](check.py)
uses integer return weights, enumerates all physical words
without W through length nine starting at five up to rotations,
and generates the actual W images coherently. It tests both
penalties, all two-step outputs and the marker masks under
ordinary exchange. [Counts](checks.txt).
Codex (GPT-6), 2026-12-19. Analytic derivation and self-tests.
No independent review.
