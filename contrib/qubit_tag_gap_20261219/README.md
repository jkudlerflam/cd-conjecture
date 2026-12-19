# Uniform gap to the complement when word alignments can overlap

## Result

**[Proved, conditional criterion]** A translation-invariant local
Hamiltonian can carry an exact block encoding even if different
alignments describe the same high-energy bit strings. This note
gives sufficient conditions for an energy gap to the complement
of the **sum** of all aligned subspaces, without any assumption on
a gap within the encoding. The [eight-state wall chain](WALL.md) and
[seven-state trimer](SEVEN.md) both admit gapped range-eight compilers.
The usual [unique-phase penalty](../qubit_range_shrink_20261211/gapper/README.md)
cannot distinguish these alignments.

Here is the precise statement. Fix a finite alphabet of distinct
binary words of length $b$ and a nonempty subset of low words.
An alignment means a residue class of word starts on the line.
On a finite interval test only whole words. A phase is valid there
if all words at that phase are in the alphabet. On a ring of
length $L$ divisible by $b$, legal strings are concatenations at
any one alignment. Write $\mathcal V_L$ for their span and set
$\mathcal V_L=0$ on other lengths.

Consider finite-range Hermitian qubit Hamiltonians depending on a
small positive parameter, with a scale $\kappa\downarrow0$. Choose
the energy units and subtract a constant per qubit as needed.
The following assumptions hold uniformly.

1. On long compatible rings the Hamiltonian preserves each aligned
   code subspace exactly. Long means above a fixed length independent
   of the small parameter.
2. The translation sum admits a local decomposition $H=\sum_i k_i$
   with diagonal local costs $p_i$ taking values in $\{0\}\cup[1,\infty)$.
   Use a fixed radius $s$ for both. For fixed $A$,
   $$
      k_i\ \ge\ p_i-A\kappa,\qquad
      \langle v,|k_i|_{\rm ent}v\rangle
      \ \le\ A\left(\kappa\|v\|^2+
                           \sum_{|j-i|\le s}\langle v,p_j v\rangle\right)
      \quad(v\ge0).                                               \tag{1}
   $$
   The absolute values are entrywise in the computational basis.
   The second bound can use a larger fixed radius, absorbed by
   enlarging $s$. Local regrouping of the same sum is allowed.
   Neither $s$ nor the size of these bounds sets the range of
   the implemented Hamiltonian. Individual coefficients may diverge.
3. Concatenations of low words have zero local costs. If $p_i=0$
   throughout an interval of length at least a fixed $B$, the middle
   after trimming $B/4$ sites at both ends has a unique valid
   alignment, and its complete words at that alignment are low.
   Take $B$ a sufficiently large multiple of four. This property
   is required locally, including intervals lifted to the line.

Let $e$ denote the thermodynamic ground energy per qubit at each
fixed Hamiltonian. For all sufficiently small $\kappa$ and all
sufficiently long rings, with **uniform** cutoffs, there are constants
$c,C>0$ such that
$$
 H|_{\mathcal V_L^\perp}\ge eL+c,\qquad
 |E_L-eL|\le C\kappa \quad (b\mid L).                              \tag{2}
$$
Thus all states within $c/2$ of the ground energy on compatible rings
lie in the legal span in the spectral sense. Incompatible rings pay
at least $c$ above the bulk reference. The theorem counts no vacuum
multiplicity. An intersection of two aligned spaces can be nontrivial.

The [finite-temperature extension](PRESSURE.md) transfers the full
thermodynamic pressure with an exponentially small correction.

The proof adapts [interval localization](../marker_order_20261218/README.md)
and [cutting and joining](../marker_order_20261218/RINGS.md).
It uses the **depth of an exact decoding failure**, which changes
by a bounded amount under any allowed local move. A small density
of wrong bits alone would allow a single freely moving defect.

## 1. Open intervals and the bulk subtraction

For a fixed Hamiltonian, bounded-range boundary terms give the
thermodynamic limit and $|E_L-eL|=O_\kappa(1)$, by comparing a
large ring with repeated copies of a shorter open or closed chain.
The constant at this step may depend on the coupling. Equation (1)
and a product of low words give $|e|\le C\kappa$.

Use the open operator on $m$ sites retaining $k_i$ only for centers
at least $s$ sites from both ends. Write $A_m$ for its bottom,
$A_0=0$. We claim
$$
                        A_m\ge em-C\kappa                         \tag{3}
$$
with a uniform constant. It suffices to treat record minima of
$A_m-em$ among lengths from 0 to $m$. For a bounded length this
follows directly from (1). For a longer record length, in any open
ground state the expected sum of $p_i$ over the first $q$ retained
centers is at most $C\kappa q$ for any fixed $q$. Indeed dropping
these centers leaves the open operator on $m-q$ sites. Apply (1)
to the dropped terms and use $A_m-A_{m-q}\le eq$. The same argument
applies at the other end.

We give details of the cut operation used here and below. In a
fixed-width window far enough from a boundary, test that all costs
in a central stretch vanish and read its low-word phase. Use
stretches much longer than $B+b+10s$, with room for all supports
and their $s$-neighbours. In each successful outcome we can choose
a fixed cut between whole low words, with a buffer longer than
$4s+2b$ of complete low words on each side. For two such windows
near opposite ends of the open chain, the preceding bound with
$q$ large and fixed implies success probability $1-O(\kappa)$.
Some specified pair of phases has probability bounded below.

For a diagonal projector onto this event, the sum of the two
unnormalized energies after projection onto it and its complement
differs from the original energy by at most $C\kappa$. Only terms
touching the test supports contribute, and their removed matrix
elements are bounded by (1) on the absolute amplitudes. This
argument also works for mixed states by linearity. The complementary
branch has at least the ground energy times its probability. Thus
the normalized chosen branch costs at most $C\kappa$ above the
original minimum. All the windows and enlarged support tests can
be taken a fixed distance inside the retained centers.

Trim at the selected cuts, trace out the ends and join any number
of copies of the retained interval into a ring. Terms lost near
either end cost at most $C\kappa$ per copy by the first part of (1).
All new terms across a join have expectation bounded in magnitude
by $C\kappa$ by the second part, since concatenated low words
force zero costs on the required buffers. Correlations inside the
retained interval are unrestricted. Taking the many-copy limit gives
$e(m-O(1))\le A_m+C\kappa$, proving (3). All end widths here are
fixed before decreasing $\kappa$.

Dropping the closing terms proves $E_L\ge eL-C\kappa$ on all long
rings. More generally, retain (1) on all centers in any interval
$I$ and compare its exterior with (3). The extra lost boundary terms
are bounded below by $-A\kappa$ each. For normalized states, writing
$F=\langle H\rangle-eL$, we get
$$
                 \sum_{i\in I}\langle p_i\rangle
                    \le F+C\kappa(|I|+1).                          \tag{4}
$$
The same bound holds for the full ring. This is the estimate that
prevents the energy cost of an isolated fault from being lost in
an extensive error.

## 2. Detecting failures without fixing an origin

For a length-$R$ interval $I$, let $d^a_I$ be the largest distance
to the nearer boundary of a failed complete word of alignment $a$,
measured from the nearer end of the word, plus one. Set it to zero
if there is no failure. Define $d_I=\min_a d^a_I$.

**Local variation.** Across any nonzero off-diagonal matrix element
of $H$, each of these functions changes by at most a fixed constant.
Indeed the changed bits fit in one bounded interval. All terms that
can contribute have support in a bounded enlargement of it. If all
words at phase $a$ meeting this enlargement are valid before the
change, the local input can be copied into a long compatible ring
at that phase. Give every other word any valid value. The same
matrix element occurs there, since all changed bits must be in the
support of each contributing term. Invariance therefore forces all
changed words to remain valid. Hence a new failure lies within a
bounded distance of an old one, or of the interval boundary. Apply
Hermiticity for the reverse statement. This reasoning uses the
summed matrix element, so cancellation between interaction terms
is permitted. The argument applies to the short intervals below
even on a ring of incompatible length.

For a bounded number of real diagonal functions $f_\alpha$ with
$\sum f_\alpha^2=1$, suppose each varies by at most $C/R$ along
such moves and depends only on $I$. Then
$$
 \left|\sum_\alpha\langle f_\alpha H f_\alpha-H f_\alpha^2\rangle\right|
       \le {C\over R^2}\left(F+C'\kappa(R+1)\right).              \tag{5}
$$
In the matrix-element sum the multiplier is
$-\tfrac12\sum_\alpha(f_\alpha(x)-f_\alpha(y))^2$.
Bound the absolute entries term by term **after** using the
variation bound where the total element is nonzero. Only terms
touching $I$ matter. Apply (1) and (4) on the enlarged interval.
For a partition using the entire ring the same estimate holds
when $L=O(R)$.

**Induction.** Choose $R_0$ a large fixed multiple of 64. For
$R=2^jR_0\le L/2$, claim that all states supported on
$d_I\ge R/16$ have $F\ge c_j$ with $c_j\ge 1/4$.
At the base, vanishing costs everywhere on $I$ would give a valid
central phase and $d_I\le B/4$, a contradiction for large $R_0$.
Thus (4) gives $c_0=1/2$ for sufficiently small $\kappa$.

At the next step take the three children of length $r=R/2$ starting
at offsets $0,R/4,R/2$. For each child $J$ ramp $d_J/r$ linearly
from zero weight at $1/16$ to unit weight at $3/32$, extending
constantly on both sides. Add one weight equal to one minus the
largest ramp. Normalize by their joint Euclidean length, at least
$1/\sqrt2$. These functions satisfy (5). Each child branch has
the preceding support condition. On the last branch every child
has a valid phase on its middle after trimming $3r/32$ at both
ends. If the three phases agree they give a valid phase on the
union of the middles. The overlaps are longer than a whole word,
and the uncovered ends are shorter than $R/16$. This contradicts
the parent event.

Two adjacent middles must therefore disagree on an overlap of
length at least $R/8$. Every complete $B$-block in that overlap
contains a nonzero cost by hypothesis 3. On the last branch
$\sum_{i\in I}p_i\ge\lfloor R/(8B)\rfloor$ even though the location
of the disagreement can vary with the string. By (4) this branch
has $F\ge 1$ for large $R_0$ and small $\kappa$. Applying (5) gives
a valid next constant
$$
              c_j={c_{j-1}-C\kappa/R\over 1+C/R^2}.
$$
The geometric sums of the losses are small enough to keep
$c_j\ge1/4$, choosing $R_0$ first and then decreasing $\kappa$.
No coupling cutoff depends on the number of scales.

**Closing the ring.** Take the largest such dyadic $r\le L/2$,
so $r>L/4$. Cover the ring with $\lceil 2L/r\rceil\le8$ intervals
of length $r$ whose starts have spacings at most $r/2$. Use the
same partition. On the last branch the middle intervals cover the
ring with overlaps of length at least $r/4$. Agreement across all
overlaps, comparing starts in lifted coordinates, forces the phase
to return to itself after distance $L$. This implies $b\mid L$
and gives a legal string. On the complement of $\mathcal V_L$ all
amplitudes on such strings are zero. Thus again some overlap has
two phases and forces a positive density of costs there. The
full-ring versions of (4) and (5) give $F\ge c$, for example
$c=1/8$ after increasing the uniform minimum length. This proves
the first assertion of (2).

## 3. Compatible rings attain the bulk energy

One still has to show that the legal space reaches the reference
energy used in the bound. Fix the small coupling. Take a sequence
$N\to\infty$ along which $s_N=E_N-eN$ tends to the liminf over
all lengths. Use translation-averaged ground states. The boundedness
of $s_N$ at this coupling and (1) give $\langle p_i\rangle\le C\kappa$
for sufficiently large $N$. All constants in this inequality can
be chosen uniformly by taking the sequence far enough.

Place $b+1$ disjoint fixed cut windows as in Section 1, with
distances of order $N$ and centers congruent modulo $b$ in one
lift. With probability $1-O(\kappa)$ all windows succeed. Among
these, some two phases agree by the pigeonhole principle. Choose
a specific pair and common phase of probability bounded below by
a constant. Condition on that event. By the projection estimate
in Section 1 this costs $C\kappa$. Split at corresponding low-word
boundaries to give rings of lengths $m,N-m$, both tending to
infinity, with $b\mid m$. Joining within each piece costs $C\kappa$
by the low-word buffers. Entanglement causes no change in the
bound, since only the two marginals are needed. Thus
$$
               s_m+s_{N-m}\le s_N+C\kappa .
$$
Since $s_{N-m}\ge s_N-o(1)$ this produces arbitrarily large compatible
$m$ with $s_m\le C'\kappa$. The first assertion of (2), with
invariance and Hermiticity, forces their entire ground spaces into
$\mathcal V_m$.

Finally fix any sufficiently long compatible $L$. On one of these
$m$-rings with $m>2L$, use translation averaging again. Take two
cut windows separated by precisely $L$. When both succeed, the
observed phases agree because every basis string in the ground
state support is legal and the low windows have unique phase.
Condition on one such common phase of probability bounded below
and split. As above $s_L+s_{m-L}\le C\kappa$. The lower bound
from (3) for the other ring proves $s_L\le C'\kappa$. This proves
(2) for all the asserted lengths.

## Verification

Analytic argument by Codex GPT-6, 2026-12-19. The two nonuniform
auxiliary limits are many copies at fixed coupling in (3), and
the choice of the liminf sequence in Section 3. Both disappear
from the final constants. No numerical or spectral extrapolation
is used. No independent review.
