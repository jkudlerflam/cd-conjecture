# Four-state nearest-neighbour walls compatible with two reading species

**[Proved, fixed-ring reduction and invariant subspaces.]**
There is a one-site translation-invariant Hermitian bond on
$0,1,A,B$ such that, in its low compression,

* A guarded $0BA0$ cannot split by the head walks.
* With one such dimer per interval boundary, either isolated
  species can walk on every edge of an arbitrary intervening
  bit string. Each head hop can implement exactly the
  [bit-changing read table](../edge_readout_20261219/README.md#specification).
* Both letters of the wall are also mobile species. There is
  no wall or vacancy letter beyond these four physical states.

This is a subspace statement. The calculation alone does not
select the guard bits, spacing or number of free heads, or
implement correlated emission. It supplies neither a charge
count nor a microscopic CFT. It goes outside the
[older traversal class](../d4_nn_unbounded_20261211/constructions_walls/D4_PORT.md)
by allowing bit changes during hops and using a projected
wall rather than a dedicated wall letter.

## Literal bond

Let $C=\{A,B\}$ and $D=\{0,1\}$. Use positive $w,g$ and
take the translated bond rows
$$
 \langle u|=-w\langle B0|+g\langle A1|,\qquad
 \langle v|=-w\langle0A|+g\langle1B|,\qquad
 Y=|AA\rangle\langle u|+|BB\rangle\langle v| .
$$
Use cyclic counts and sum bond terms over all positions.
Set
$$
 H=U(N_{AA}+N_{BB})+N N_{AB}
   +\sqrt{UM}(Y+Y^\dagger)+M Y^\dagger Y+K .
$$
The product is on one bond. Use $K$ equal to the
[edge hops](../edge_readout_20261219/README.md#specification)
of strengths $w,g$ and their adjoints. First let $U$, then
$N$, then $M$ tend to infinity on a fixed ring of length
at least five. For these choices there are 14 reversible
pair entries and seven diagonal bond entries. There are four
real controls after scaling $K$ to $w=1$. Both $B0,AA$
and $B0,1A$ change both letters, so the ratio
$\sqrt{UM}w/g$ survives removing constants, a telescoping
term and a common scale.

## The contact squares

Let $P$ be the word space avoiding $AA,BB,AB$. Its only
possible adjacent C's are the dimer BA. On $P$ let $R$
be the compression of the sum of the triple squares
$$
         |u\,A\rangle\langle u\,A|
                   +|B\,v\rangle\langle B\,v| .                  \tag{1}
$$
In the limits above the finite levels converge to the
compression of $K$ to $\ker R$ in $P$.

First eliminate $U$ to words with no AA or BB. Each
emission from this space creates a charged pair. At fixed
$N,M$ the return is minus $M$ times the inverse form of
the sum of $Y$ against $N_{AA}+N_{BB}$ on its positive
space. Errors are $O_L(U^{-1/2})$ with constants depending
on the fixed parameters by the resolvent expansion.
Next eliminate $N$, simply restricting to $P$ at order
one. These are the only two inverses needed to compute
the order-$M$ charge.

On a word in $P$, an input $s\,d$ for the AA row cannot
have A immediately before $s$. Thus the new AA has
charge one unless followed by A, in which case it makes
AAA with charge two. Any shifted return in AAA uses
the last pair and leaves A adjacent to the new species,
giving AA or AB. It is excluded in $P$. On the BB row
an input $d\,s$ cannot have B after $s$. The only extra
charge comes from a preceding B, with the shifted return
leaving AB or BB. There are no other charged pairs.
Thus the counterterm cancels each return except with the
indicated exterior letter, where it leaves half the
square. This gives $M R/2+P K P$. At fixed length the
positive spectrum of $R$ has a gap above its kernel.
The last limit gives the claimed compression by inertia
and the eliminated block equations. No length-uniform
estimate of that gap is assumed.

## Invariant tapes

Place disjoint $0BA0$ blocks in cyclic order. In each gap
put an arbitrary binary tape, possibly empty. In a chosen
subset of the gaps insert one head of either species at
any cut, including either end. Hold the blocks and the
chosen subset fixed. These words lie in $P$, and the only
triples touched by (1) are B0A, A1A and B1B. None occurs.
In particular contacts with the heads across a guard have
form $s0B$ or $A0s$.

A hop of an isolated head across a data bit gives another
such word and keeps the entire matrix element. A hop
across a guard toward the dimer would make a run of at
least three C's. It is removed by $P$. Finally, on a
guarded dimer the entire left release on $0B$ gives $u$
with the next A fixed, and the entire right release on
$A0$ gives $v$ with the preceding B fixed. Each vector
after $P$ is in the range of the corresponding compressed
square in (1), or vanishes. This argument fixes *every*
outside letter and works even if some output words are
missing. In particular single shared guards also block
either release. For disjoint blocks this proves invariance
and gives precisely the sum of the separate path walks.
Hermiticity decouples the complement.

## Checks

Codex GPT-6, 2026-12-19. No independent review. Run
`python3 dimer.py` here with standard Python 3, a few
seconds. [Code](dimer.py) and [output](dimer.txt). At
$w=3,g=2$ it compares twice the literal order-$M$ form
with (1) column by column on all $P$ words up to rotation
at lengths 5 through 10. It checks truncated guard escapes
and all one-head tapes up to seven bits. Counts of marked
sides use every marked position of one representative
per orbit.

A [further bond term](TURNS.md) gives independent X and
Y turn strengths on the same paths with a common scalar
endpoint shift.

There is also a [restriction on long markers](RUNS.md)
made solely through charged carrier bonds, with the
open-run kernel computed for a one-pair example.
