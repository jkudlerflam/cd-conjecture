# Two wall sites on a five-letter nearest-neighbour chain

## Result

**[Proved, fixed-ring reduction.]** For the one-site translation-
invariant Hermitian bond below the five physical letters are
$0,1,A,B,W$. Write $D=\{0,1\}$, $C=\{A,B\}$. At low energy
one can enforce exactly the following space.

* Every C has no C neighbour.
* Each W run is either $AWWB$ including its two guards,
  or $dWW e$ with $d,e\in D$. There are no other W's.
  An A immediately before WW and a B immediately after it
  cannot be shared. Data letters may be shared.
* The $AWWB$ guards are fixed in the compression of ordinary
  nearest-neighbour head walks. An isolated A or B can move
  through the payload bits, stopping one bit short of another
  C or the bare WW.

This gives paired release of the guards. A further
[record mechanism](#role-in-the-recorded-construction)
is needed for a growing free band. No central charge is
claimed. The letters and intermediate Hamiltonian differ
from [the other five-letter grammar](../d5_bond_marker_20261219/README.md).

## Literal bond and limits

Use cyclic counts and write $T(x,y)$ for the translated sum of
$|x\rangle\langle y|$ and its adjoint. Put
$$
\begin{split}
 D_1 &= N_{AB}+N_{WA}+N_{BW}+\lambda T(BW,WA),\\
 D_2 &= N_{AA}+N_{BB}+N_{BA}-\tfrac34 T(AA,BB),\\
 V   &= T(WW,AA)+T(WW,BB)+2T(AW,BA),\\
 Z   &= 5N_W-2N_{WW}-4N_{WB},\\
 H   &= U D_1+N D_2+\sqrt{NM}\,V+M Z + K .
\end{split}                                                   \tag{1}
$$
Here $N$ without subscript is a scale. Split site terms
evenly. Let $|\lambda|<1$ be real and $K$ be any fixed
Hermitian bond sum. On each ring $L\ge5$ take $U=s^{-6}$,
$N=s^{-2}$ and $s\downarrow0$ at fixed $M>0$, then take
$M\to\infty$. The lowest $\dim P$ energies converge to
those of $P K P$ and their combined projection to $P$,
the word space in the result.

At $\lambda=0$ before adding $K$ there are four reversible
pairs, eight diagonal bond projectors and one onsite cost.
Nonzero $\lambda$ adds a fifth pair. There are two scale
parameters after choosing units for $K$, plus the optional
mixing $\lambda$. The absolute ratio of the $AA,BB$ mixing
and $WW,AA$ emission entries is $\tfrac34\sqrt{N/M}$.
They change both letters and survive subtraction of an
additive constant, a telescoping term and a common scale.
The model still has a severe hierarchy.

## Proof

The kernel of $D_1$ consists of words avoiding $AB,WA,BW$.
Its gap is at least $1-|\lambda|$ by the two-by-two bond
inequality. Denote its projection by $P_1$. On $P_1$ the
kernel of $P_1D_2P_1$ consists of words also avoiding
$AA,BB,BA$, with gap at least $1/4$, again by the bond
inequality. Write $P_2$ for this regular space. Its W runs
start after a bit or A and end before a bit or B.

At fixed $L,M,K$ in a bounded energy window the first
Schur correction is $O(N^2/U)=O(s^2)$ in norm.
The second elimination has off-block norm $O(\sqrt N)$.
The $V$ compression to $P_2$ vanishes. Replacing the
second high inverse by the leading inverse costs
$O(N^{-1/2})$ in the return. The reduced interaction,
apart from spectral subtraction, is therefore
$$
 P_2 K P_2 + M F+O_{L,M,K,\lambda}(s),\qquad
 F=P_2[Z-V P_1(P_1D_2P_1)^{-1}P_1 V]P_2,
$$
where the inverse acts only on $P_1-P_2$.

### Complete intermediate list

All changes start on regular words. A forward $AW\to BA$
has a bit immediately to its left. The next letter must be
a bit or W to survive the $AB$ test. In that case the new
BA is an isolated pair of C's with charge one, so the
return subtracts four. Only its own reverse can restore
regularity. When the next letter is B this move is absent.

For $WW$ replacing it by AA is possible exactly when the
left flank is a bit or A and the right one a bit or W.
For BB interchange left and right and interchange A and B.
These are all forward moves. There is no inverse input on
a regular word. The following list includes the $D_2$ mixing
inside the actual intermediate.

1. Between bits the two images are AA and BB. Their charge
   matrix has diagonal 1 and off-diagonal $-3/4$, so the
   vector $(1,1)$ gives inverse form 8.
2. With a bit on one flank and W on the other, only one
   of the two images survives and its charge is one.
3. With A to the left and a bit or W to the right the
   image is AAA. In $P_1$ only the first pair can mix,
   giving BBA. The charge matrix has diagonal 2 and
   off-diagonal $-3/4$, so the diagonal inverse is $32/55$.
   On reflection with species exchanged the two images are
   BBB and BAA with the same weight.
4. All other cases give zero.

The only second move to a regular word reverses the original
pair position. In the triple AAA a shifted replacement by
WW leaves WA. The BB in BBA gives the same obstruction,
and replacing its BA by AW leaves adjacent C's. In BBB or
BAA the shifted WW leaves BW, and converting BA in BAA
leaves WA. A disjoint move cannot erase a surviving adjacent
pair. These checks establish diagonality, including the
mixed high states. The large gain 8 between two bits is
the reason for the $AA,BB$ mixing.

### Run comparison

Let $k$ be the W run length and $a$ the number of its C
flanks. Group the above shifts by run. Its contribution to
$F$ is
$$
\begin{array}{c|c}
\text{run}&\text{cost}\\\hline
 k=1,\ a=0 & 5\\
 k=1,\ a=1,2 &1\\
 k=2,\ a=0,2 &0\\
 k=2,\ a=1 &4-32/55\\
 k\ge3 &3k+2-4a-(2-a)-32a/55 .
\end{array}
$$
For $k\ge3$ only the first and last WW can contribute
returns. An all-W ring costs $3L$. All nonzero costs are
at least one. Thus $F$ has precisely the claimed kernel and
gap at least one. Taking $M$ large now gives the final
compression with errors $O_{L,K}(1/M)$. In each step the
eliminated block is positive at bounded thresholds so
inertia compares ordered levels, and the block equations
give vanishing eliminated components. One may take a
threshold above $\|K\|+1$ for the whole limiting cluster.

Changing a single guard by an exchange leaves exactly one
C flank, which is excluded. Moving a free C up to the
adjacent bit of a bare wall would also leave one flank,
and the same reasoning applies to reverse moves. A free
head cannot touch a second C. These arguments cover a
single bit shared between two bare walls as well.

## Role in the recorded construction

The formal shortening $0 A W W B 1\to s\,d\,W W\,e\,t$
leaves two physical bits to store the initial species
$s,t\in C$. The wall penalty alone gives equal half-release
costs. Independent half amplitudes at equal denominators
factorize, an obstacle to the
[correlated return](../two_rail_turn_20261219/RECORDS.md).
Conditional contact and read rules are also needed.

## Reproduction

Run `python3 walls.py` here with NumPy, about six seconds.
The [test](walls.py) enumerates all regular necklaces on
5–9 sites. It constructs and inverts the full connected
intermediate matrix for each emission and compares every
output to the run formula. [Counts and maximum errors](walls.txt).
Codex (GPT-6), 2026-12-19. Analytic proof and self-checks.
No independent review.

The [record penalty](RECORD.md) now distinguishes half-release
costs in ratio two and removes shared data tags. This gives the
necessary nonproduct denominators, conditional on implementing
the two physical release alternatives and protecting the records.
