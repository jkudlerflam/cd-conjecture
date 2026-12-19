# A uniform high rotation for the alternating bond

**[Proved, local form estimate.]** Use [bond (8)](ALTERNATING.md)
at $0<t<1/100$, $M\ge1$, on sufficiently long rings. Its lower
terms can also be those of the [all-even variant](ALL_EVEN.md).
Write
$$
 (U,T_0,N,H)=\Lambda(d,a,w,1),\qquad d\gg a\gg w\gg1.
$$
The letters $d,a$ here are **ratios** local to this proof.
There are five physical states. At fixed $t,M$ first take $w$
large, then $a$, then $d$, then $\Lambda$. All these choices
can be finite, independently of length.

Use the conventions on local entries, buffers, absolute forms
on nonnegative vectors and symmetric circuits in [the local
proof](LOCAL.md#local-operations). Denote a maximal string of
nonbits by a block. Choose a sufficiently large **fixed** integer
$K$ exceeding ten times the ranges of the subsequent elementary
gates. A regular block with W's has the form $A^i W^k B^j$,
$i,j\in\{0,1\}$. Other regular blocks are single C's.
Allow also a ring of W's.

For any $\delta>0$ a bounded-depth circuit arbitrarily close to
identity on fixed supports gives the following decomposition.

* On regular neighbourhoods keep [(2)](README.md#what-the-high-scales-give)
  with $R$ evaluated at $z=1$ and **$J_\infty$**. From $F$
  subtract $8/(k-1)$ on each bare run between bits of even
  length $4\le k\le K$.
* There are positive local balances commuting with each
  [detector](DETECTOR.md) and vanishing on perfect windows,
  and diagonal prices of at least $c\Lambda w$ per CC,
  $c\Lambda$ per BW or WA for a numerical $c>0$.
* Besides fixed fractions of these high prices
  and $\delta I$ per centre, allow an absolute payment at most
  $M/2$ per W on long faulty runs. It suffices to use W sites
  in nonbit blocks of length at least $K/3$ with a locally
  visible W triple. At high defects use the higher prices.
  The coefficient $1/2$ allows spare margins. These estimates
  persist through the two later circuits with the
  [bit boundary convention](LOCAL.md#how-to-commute-with-both-penalties)
  when their gates are sufficiently close to identity.

All absolute payments permit grouping with the corresponding
positive diagonals. Constants and radii can depend on $K$.
The key point is that $K$ can be chosen **before** $t,M$.

## Which columns to rotate

Write $D=d D_1+a D_2+w D_3+D_4$ for the four penalties in (8)
and $V=\sqrt d V_1+\sqrt w V_3+V_4$ for the forward emissions,
so the full operator is
$$
             \Lambda D+\sqrt\Lambda B+C_0,\qquad
             B=V+V^\dagger .
$$
In this notation $V_1=\sqrt M Y$, $V_3$ sends WW to AA
and the $v$ row to BA, and $V_4$ sends $0W$ to BW with
coefficient $\sqrt{2t}$. The term $C_0$ contains the
counterterms and the lower interaction. Already
$P(BW,WA)+N_{BW}\ge (N_{BW}+N_{WA})/3$ on a bond.
Thus $D$ dominates the indicated diagonal tests while leaving
fixed fractions of the two switch penalties available. Its
kernel consists of regular words.

Split each forward emission by the length of the **output**
block containing its two sites. Write subscripts $s,l$ for
length at most $K$ and greater than $K$. These tests have
finite range even on words with no bits. On regular inputs
define the columns
$$
        A=D^+ V_s+d^{-1/2}D_1^+ V_{1,l},
              \qquad S=A-A^\dagger .
$$
A plus superscript denotes the inverse on the orthogonal
complement of the kernel. Both terms admit local extensions.

1. $D$ preserves bit sites and acts independently on the
   intervening blocks. All blocks except the one emitted into
   are regular and stay unchanged. The exceptional one stays
   orthogonal to its regular subspace. Thus for short outputs
   only finitely many inverses occur. Also no return can pair
   two different exceptional blocks, or a short and a long
   output, even if the inputs had different bit sites.
2. For $V_{1,l}$ the [first-switch graphs](GATES.md#record-costs)
   have at most four vertices. Starting at the AB emission
   only the W's just outside can switch, and any further AB
   is a diagonal charge. These components are orthogonal to
   the regular words and the initial AB is orthogonal to
   $\ker D_1$. The inverse column has bounded support and
   coefficients at fixed $t,M$, including on long blocks.

Test input regularity on a buffer containing all affected
pairs and extend by zero elsewhere. The outputs have a high
defect in that buffer. The identity on regular inputs is
$$
 DA=V_s+\sqrt d V_{1,l}
         +O_{K,t,M}((a+w+1)/\sqrt d)
$$
in local size. For the last term only bonds close to the
changed sites can act. All statements on regular inputs
apply with larger regular buffers by extension with bits.

For the short blocks the negative return $-V_s^\dagger D^+ V_s$
converges in local size to the successive answers of
[the component proof](ALTERNATING.md) restricted to these
outputs. In fact on each block take $E_i$ to be the difference
of the joint kernel projections through steps $i-1$ and $i$.
Scale by $p_i^{-1/2}$ on $E_i$ with $p=(d,a,w,1)$.
The congruence of $D$ tends to the positive direct sum
of $E_i D_i E_i$ there. Off-diagonal blocks $i<j$ cost
$O_K(\sqrt{p_j/p_i})$ since only penalties from $j$ onward
can act. The scaled forward columns tend to
$\sum_i E_i V_{i,s}$ since each $V_i$ has zero projection
on the kernel through its own step. This proves the claim
by finite matrix inversion and gives a uniform bound on
the short inverse columns for fixed $K,t,M$. No lower bound
on a signed component gap as block size increases is used.
## Expansion

Use the symmetric gates for $S/\sqrt\Lambda$. Besides
$\Lambda D$ the expansion gives
$$
 \sqrt\Lambda(B+[S,D])
 + C_0+[S,B]+\tfrac12[S,[S,D]]+O(\Lambda^{-1/2})
$$
locally at fixed ratios. Set aside **unchanged**
$\sqrt\Lambda(\sqrt w V_{3,l}+V_{4,l}+\mathrm{h.c.})$.
In the remaining square-root coefficient every term has a
high endpoint. For the commutator this follows from $D$
at one end of each product. After grouping with one regular
endpoint only the small error in $DA$ survives. By the
two-endpoint payment rule using $\Lambda$ at its faulty
end it costs arbitrarily little at the clean end for large
$d$ at fixed $K,t,M,a,w$. With faults at both ends the
required high fractions tend to zero as $\Lambda$ grows.

The finite part on regular endpoints is
$$
              C_0-A^\dagger V-V^\dagger A+A^\dagger D A.
$$
This gives the short return and
$-V_{1,l}^\dagger D_1^+V_{1,l}$ on long outputs, up to
$O_{K,t,M}((a+w+1)/d+(\sqrt w+1)/\sqrt d)$ locally.
Here the last term bounds cross returns with the omitted
emissions. Finite terms with a high endpoint cost arbitrarily
little at the other endpoint as $\Lambda$ grows. One may
group by the changed sites and subtract a telescoping
diagonal as in [the local conventions](LOCAL.md#local-operations).

Consequently all record squares are present at $z=1$.
All short returns have precisely the rules of (8), with
the two inverse errors made as small as desired. No long
WW gain was included, accounting for the cutoff in $F$.
For the other two long returns the difference from the
stated regular operator is a sum of omitted cancellations.
These are the $|v\rangle\langle v|$ squares with no exterior C
and the $2tN_{0W}$ terms with neither blocking condition,
restricted by the long output test. In each case the test
uses only the exterior, since both output sites are nonbits.
The absolute row and column sums per trigger are at most
$C M$ with a numerical constant, independent of $t$.
Every incident regular word has an end of a large nonbit
block within two sites of the trigger, as detailed below.
In particular there is no charge proportional to $M/t^2$
at long ends.

## Why long interiors are inexpensive

On **all** inputs, keep the long test and split the sum of
$WW\to AA$ on long blocks into half the sum on triples
$$
 \tfrac12\sum_{WWW}(|AAW\rangle+|WAA\rangle)\langle WWW|
$$
and half an emission per missing exterior W of each WW pair.
Each triple has the same block test at its two pairs. The
identity
$$
 |AAW\rangle+|WAA\rangle
  =(|AAW\rangle+|BBW\rangle)
   -(|BBW\rangle+|BWA\rangle)
   +(|BWA\rangle+|WAA\rangle)
$$
uses exactly three penalized vectors. For each plus vector
$g$ on the right reserve $\Lambda a/16$ or $\Lambda d/16$
times $|g\rangle\langle g|$ according to its switch, with
the third letter and long test imposed. This fits inside a
quarter of the corresponding bond penalty, since there are
at most two adjacent triples and at most two uses per triple.
The conditions are diagonal and constant across the switch.
The signed cross entry has coefficient $2\sqrt{\Lambda w M}$.
Completing its square costs at most $64 w M/a$ at WWW
when $d\ge a$. Hence the total per such triple can be made
less than $M/20$ by increasing $a/w$. Put this diagonal in
the square and subtract the same small payment.

These completed squares are positive and commute with
every detector. All their changes are internal to a nonbit
block longer than $K$. A matching detector window starts
and ends with bits and has no such interior block. The same
commutation for the remaining switch penalties follows
from [the detector proof](DETECTOR.md). The balances can
be kept local by subtracting each reservation on its own
bond with the conditioning displayed above. All vanish on
perfect neighbourhoods.
## End payments and stability

For each remaining long transition reserve a fixed small
fraction of $\Lambda w$ at the output AA or BA, or of
$\Lambda$ at BW, on the changed bond. Only boundedly many
preimages use that bond in a given output word, independently
of $K$. These fractions can be chosen leaving half the
available diagonal high budget. The opposite payments for
the absolute entries are now at most $C M$ each by the
two-by-two test. Indeed the respective amplitudes are
bounded by $4\sqrt{\Lambda w M}$ and $\sqrt{2\Lambda t}$.
This costs no growing ratio on an input.

On a regular neighbourhood the remaining WW entries require
a missing W on one side, hence a bit or a terminal C.
For BA and BW the input is AW or contains a bit. In the
first case A starts its block. In the second, removal of a
bit can join two blocks. Since the output block has length
greater than $K$, one of the two exterior nonbit strings
has length at least $(K-1)/2$. Thus in every case a block
of length at least $K/3$ has an end at distance at most
two from the bond. The same reasoning applies separately
to both endpoints of the omitted finite cancellations.
There are only a numerical constant of such triggers per
end. When the required local regularity fails, the $C M$
payments instead fit in arbitrarily small high fractions
for large $\Lambda$ with $K$ fixed.

Distribute each end bill equally among the first
$\lfloor K/8\rfloor$ W's inward, skipping an initial guard.
They all lie on triples. A W is billed from at most two
ends, each with a bounded number of bills. Thus for $K$
large enough their total is at most $M/10$ per W. This
allocation is local. It only needs the first portion of
the block and the length threshold. On a ring of W's only
the interior estimate is needed. For precise diagonal tests
one may grant $M/10$ on every W lying on a W triple in a
block of length at least $K/3$, and $M/20$ on the centre
of every long WWW, using the high prices near irregularity.

Each later elementary gate is bracketed by unchanged bits
and has regular interior at both ends. It commutes with
each high bond and test. It cannot change any part of a
block longer than its range or either bracketing bit of
such a block. The inverse move has the same property, so
also the long tests and the designated W payments are
preserved. For the completed triple squares a gate acting
in their support would need two such bounding bits, which
is impossible. Outside the block it leaves the conditioning
unchanged. Thus these positive balances are unchanged.
For the absolute bounds use the product of entrywise
absolute gates in the finite causal cone. It preserves each
funding test and has norm $1+o(1)$ for fixed $K$ as the
later gates approach identity. The spare fractions suffice
with at most $M/2$ per designated W. This proves the claim.

Codex (GPT-6), 2026-12-19. Analytic proof, no independent review.
