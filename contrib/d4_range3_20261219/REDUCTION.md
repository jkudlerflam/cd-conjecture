# The marker shortens by two sites

Use the exact [three-site interaction](README.md) at fixed
length. All errors $O_L$ here are in operator norm at fixed $L$.
They may depend on $L$, uniformly for $0<g\le1/12$ and
$0<\eta\le1/16$.

## Allowed words and the high inverse

Put $P=1_{\{Q=0\}}$ using the unweighted forbidden count.
Its words consist of arbitrary data, isolated A or B, long
markers $AABB$ with required neighbouring bits $0,1$ on their
left and right, and short markers $BA$ with a data bit on
each side. Indeed a maximal run of at least two C's starts
with $AA$ after 0 or $BA$ after a bit, and ends with $BB$
before 1 or $BA$ before a bit. The only interior steps are
$AA\to AB\to BB$. There is no all-C cycle. An isolated C
is called mobile. On $P$ the three counts $m,a,h$ of the
[specification](README.md) count long markers, short markers
and mobile heads.

Each of $U,V$ maps $P$ to words with positive **weighted**
penalty $D$. For $U$ the respective changes of $0AABB1$
give $ABABB1$ and $0AABBB$. The reverse inputs $ABA,BBB$
are forbidden. For $V$ the two forward changes give
$$
      s_d d BBB1,\qquad 0AAA e s_e ,
$$
with $s_0=A,s_1=B$. On the inverse move $s_d d B\to0AA$
the original B followed by a letter is either isolated or
starts a short marker. Thus the new AA is followed by a
bit or another A. The possibilities on the other inverse
$A e s_e\to BB1$ are a bit or B immediately before BB.
Every one of these possibilities carries positive weight.

The diagonal $Z=t^{-12}D+t^{-7}Q$ on the complement costs
at least $t^{-7}$. The perturbation has norm $O_L(t^{-6})$,
so that block is positive in $|E|\le1$ for sufficiently small
$t$. The outer coupling
$Y=(1-P)HP$ obeys $\|Z^{-1}Y\|=O_L(t^6)$ by the weighted
support just proved and the order-one bound on the other
transitions. The Neumann series for the high inverse between
these endpoints costs $O_L(t^6)$ beyond its first term,
since one middle insertion costs $O_L(t^{-6})$ and each
further product with $Z^{-1}$ gains a factor $O_L(t)$.
In the first term the two large couplings use
$t^{12} D^{-1}$ up to relative $O_L(t^5)$, and terms with
a bounded endpoint cost $O_L(t^6)$ or less. Use the inverse
only on $D>0$.

In the following display all operators are compressed to $P$,
with $D^{-1}$ acting on the high words. Let $K$ consist of the
$3h+2a$ cost, walks, reads and turns. Apart from the spectral
subtraction the low Hamiltonian is
$$
\begin{split}
 K_*&+t C_1+t^2 C_2+t^4(\nu m+g^4 E_\beta)+O_L(t^5),\\
 K_*&=K+\eta(3m-2 U D^{-1}U),\\
 C_1&=-\sqrt{2\eta}(U D^{-1} V+V D^{-1} U),\\
 C_2&=2m-V D^{-1}V .                                             \tag{1}
\end{split}
$$

## The contact cost is diagonal

For $UD^{-1}U$ a second low step must undo the same triple.
On the left change the newly created $ABA$ inside $ABABB$
is unique. It has no overlapping $BBB$ and there is no
second $ABA$ starting earlier, since an incoming C run
cannot end in $AB$. On the right change the newly created
$BBB$ at the end of $AABBB$ can extend into another B.
Undoing at a later triple would still leave the first $BBB$.
There is no overlapping $ABA$. A remote change cannot
remove the violation.

For data immediately beyond both guards the denominators
for the left and right changes are respectively 2 and 1.
In $ABABB$ the affected weighted triples are a data letter
followed by AB, and ABA itself. The triple BAB has weight
zero, though it is forbidden. In $AABBB$ only BBB contributes.
This cancels $3\eta$ per long marker. Replacing the exterior
data at one end by an **isolated** C gives the following changes.

* An incoming C before $ABABB$ removes the data-AB penalty
  and creates no positive-weight triple, for either species.
  The left denominator drops to 1, lowering the energy by
  $\eta$.
* After $AABBB$ an isolated C creates one additional $BBA$
  or $BBB$. The right denominator rises to 2, raising the
  energy by $\eta$.

If the exterior is another C run, a long marker there would
require sharing opposite guard values. Only a short marker or
an isolated head can therefore disturb a denominator. Each
affects at most two returns, whose denominators are always
at least one. The absolute residual is bounded by $4\eta(a+h)$.

## The first kernel

In compression the walk coefficient vanishes if exactly one
of the two exterior neighbours is C. A step with both such
neighbours would have to transfer a letter from one C run
to another. The only allowed run lengths are 1, 2 and 4.
Hence a possible step of this kind must shorten a two to a
one and grow a one to a two. Moving to the right would have
to make A, the end of BA, the start of another short marker,
which is impossible. The reverse is excluded too. All remaining
walks move just isolated heads. Changing one C inside a marker
also violates the fixed spelling. Thus a read or turn in
compression acts only on a mobile head. Reads cannot flip
the data guard immediately before a marker because they
require another bit after it.

Each mobile head sees at most two walks, one read and two
turns. The diagonal estimate and the absolute row sums give
$$
       K_* \ \ge\ (1-3g-4\eta)h+(2-4\eta)a\ \ge\ (h+a)/2 .
$$
With no short marker or head every priced term cancels.
The kernel $P_0$ consists precisely of concatenations of single
bits and $0AABB1$ on a ring. In particular a pair of consecutive
long markers has two separate guards, since the facing values
are different.

## The source and the records

On a neutral word $C_1P_0=0$ and
$$
 C_2 P_0=-\sum_{\text{markers}}\ \sum_{d,e=0,1}
    w_{de}\,|s_d\,d\,B A\,e\,s_e\rangle\langle0 A A B B 1|P_0 ,
 \qquad w_{de}=r_d r_e\left({1\over2+2d}+{1\over2+2e}\right).   \tag{2}
$$
The local replacement is understood separately at each
marker, leaving the other letters intact. Here $r_0=1$,
$r_1=\sqrt2$. To verify (2), the high outputs from the two
halves of a long marker have just the extra $dBB$ and $BBB$,
or the extra $AAe$ and $AAA$, giving the stated denominators.
Each can reverse or convert the opposite half. The two
diagonal returns per side sum to one per side, canceled by
the $2m$ term. For the mixed returns, a contact inverse on
a fresh $BBB$ leaves an invalid $BB$ run. Changing the
other half after either contact also leaves a forbidden
run. A complete finite verification of this local list is
provided in [contexts.py](contexts.py), including zero
payload lengths and any overlap with neighbouring markers.

For completeness, the enumeration uses all factors around
a chosen $0AABB1$ in a concatenation of the three tiles
$0,1,0AABB1$. A first move from neutrality has support
$[6,8]$ after shifting coordinates. At least one forbidden
triple now starts in $[4,8]$. A second move reaching $P$
must meet such a triple, so its start lies in $[2,10]$.
Every test meeting either change is within positions 0
through 14. All left and right contexts of the requisite
length are generated by truncating prefixes of the forward
and reversed tiles, respectively using the reversed tiles
for the left suffix. The script checks the weighted denominator
and the complete multiset of legal outputs for each directed
first move, over 2,090 contexts. This is a finite check for
all rings of length at least 15, since any periodic continuation
is covered. The local list implies $P_0 C_2 P_0=0$.

## From the source back to the data

The order-$t$ operator annihilates $P_0$ in both directions.
The remaining inverse on $P-P_0$ has a uniform zeroth-order
gap, and at fixed $L$ its corrections in (1) are $O_L(t)$
in $|E|\le O_L(t)$. Thus the next coefficient, at $t^4$, is
$$
 P_0(\nu m+g^4 E_\beta-C_2 K_*^{-1} C_2)P_0,                    \tag{3}
$$
with $O_L(t^5)$ energy error. The inverse is on $P-P_0$.
This comparison applies to ordered levels by the signs of
the two eliminated blocks and the inertia of the Schur
complements at each real threshold. The eliminated components
converge to zero by the block equations.

Assume at least two markers. The changed marker in (2) is
the only short one. It keeps its position, and the data
guards $d,e$ on its two sides cannot change under $K_*$.
Indeed they cannot be crossed by a head, and the read at the
last position before a guard is disabled. The heads cannot
cross the outer guards of the next long markers either.
Each head moves through exactly its original payload bits.
At a far end the neutral right guard of the preceding long
marker gives $B1C$ and the neutral left guard of the next
long marker gives $C0A$. At a near end the short marker
starts with B and ends with A. Neither intended turn can
act on a mobile head there. Any turn flipping a marker
letter is prohibited by its spelling. There is only one
mobile head per intervening interval, so no other $C D C$
pattern acts as a turn on one. The contact shifts derived
above give $+\eta$ at position zero of the left tape and
$-\eta$ at the last position of the right tape. These rules
also apply on an empty tape. Two heads of cost three and
the short marker of cost two give four on each path.

The four source records therefore have identical propagation
and return independently to the same six positions. Off-diagonal
matrix elements of (3) cannot change the marker mask. The
single-marker sector may put both heads in one tape. There
the source and the inverse have bounded norm, which is enough
for the [spacing proof](BAND.md). The beta term in (3) flips
both bits of a pair, so only edges wholly in a payload survive.

Codex (GPT-6), 2026-12-19. Analytic reduction with an exhaustive
local transition check. No independent review.
