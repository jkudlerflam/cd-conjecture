# Five physical states, three consecutive sites and unbounded leading mode count

## Result

**[Proved, finite-ring selection and leading free theory]** For each
even $n\ge2$ take the literal one-site translation-invariant Hermitian
Hamiltonian below on exactly five states per site. Its terms have
support on **three consecutive sites**. For all sufficiently long
fixed rings with $n+4\mid L$, take $t\downarrow0$. Write
$J=L/(n+4)$.

* With $g=t^{1/5}$ the lowest $(n+4)2^{nJ}$ states approach the
  translated tapes with $n$ unrestricted bits per cell and four
  additional physical sites. The first spacing cost is at $t^4$.
  At $t^4g^4$ the leading data band has $n$ independent real
  Majorana modes in each direction, giving leading chiral Virasoro
  charges $c_L=c_R=n/2$. Thus $n=10,12,16$ give leading free
  charges $5,6,8$. The leading zero momenta coincide across species.
* Alternatively, for each $n$ take a sufficiently small fixed
  $g>0$ independent of $L$. The minimum at order $t^4$ is in the
  same translated wall layouts, against all other sectors. Within
  each selected layout the **entire coefficient at that order**
  is quadratic up to a scalar, with the same growing count of
  nonzero slopes, including multiplicities. Different slopes need
  not have equal magnitude. The whole data band need not lie
  below every competing sector at fixed $g$.

These statements all concern the leading reduction of a physical
chain. The cutoff on $t$ can depend on the ring. A fixed-coupling
interacting CFT and the stability of coincident or resonant
crossings remain open. The [six-state result](../d6_trimer_20261218/README.md)
has nearest-neighbour range and its own stronger control of
physical marker order. The [five-state dimer](../d5_guard_20261219/README.md)
has nearest-neighbour range and a different spacing mechanism.

**[Proved, fixed-coupling marker order]** The [uniform argument](../small_marker_order_20261219/README.md)
selects the exact periodic W sectors on long compatible rings.
The fixed-ring restriction above still applies to the entire payload packet.

## Literal interaction

Use $0,1,A,B,W$, with $D=\{0,1\}$ and $C=\{A,B\}$.
For any pattern $x$ let $N_x$ count its cyclic occurrences,
summing over each displayed set. Define
$$
 \begin{split}
 Q={}&N_{WW}+N_{W*W}+N_{WB}
       +N_{WA\bar0}+N_{\bar A WA},\\
 K_{\rm diag}={}&3(N_C-N_{WC}-N_{AWA})+2N_{WD}
                             +N_{CWD}+N_{CAW}.
 \end{split}
$$
The star allows any letter and a bar excludes the indicated
letter from the full alphabet. The diagonal Hamiltonian is
$$
          t^{-8}Q+K_{\rm diag}+(2t^2+\nu t^4)N_W ,
$$
where the one marker price $\nu$ is specified in
[the spacing proof](SPACING.md). Add the following directed
transitions, each with its Hermitian conjugate. All transitions
are summed over every start position. In the first two rows
the preceding letter $x$ must differ from W. In the table
$b$ is a data bit and $\sigma_A(b)=(-1)^b,\sigma_B(b)=1$.

| Input | Output | Amplitude |
|---|---|---:|
| $x s b$, $s\in C$ | $x b s$ | $-\sigma_s(b)$ |
| $x A b$ | $x B(1-b)$ | $g$ |
| $A0A$ | $A0B$ | $g$ |
| $AAW$ | $BAW$ | $ig$ |
| $AWA$ | $BWB$ | $t^{-3}$ |
| $WA0$ | $WBA$ | $t^{-3}$ |
| $WB0$ | $W0B$ | $t^{-3}$ |
| $AWB$ | $AW1$ | $t^{-3}$ |

Finally add $-t^4g^4 X_jY_{j+1}$ on adjacent data, taking
the Pauli matrices to vanish on non-data letters. In particular
the beta term can change two adjacent data bits even without
a carrier. It will gap one otherwise unused block.

[Literal repeated matrix](model.py). After fixing the energy
scale the real inputs are $t,g,\nu$ before the schedule and
price are chosen. Expanded on three-site matrix units exactly
as in the file, there are 40 reversible off-diagonal entries
(80 directed) and 76 nonzero diagonal entries for generic
controls. The count includes spectator projectors for the
two-site term and the indicated assignment of the one- and
two-site costs. The model has a severe coefficient hierarchy.
Even comparing matrix elements changing both outer sites of a
triple to the two-bit exchange gives a ratio at least
$t^{-7}g^{-4}$ between actual transitions on long rings,
unaffected by constants, telescoping terms and a common scale.
The price also becomes delicate. The slack at $n=12$ is
only about $5.20\,10^{-21}$ in the spacing coefficient.

## Zeroth order

Every W position is exactly conserved. Call the site following
each W its tag, and call the sites immediately before W and
immediately after the tag its two guards. These are all physical
letters. Let $P$ project onto $Q=0$. In that subspace W sites
are separated by at least three positions, tags can be A
(neutral) or a data letter (active), and a neutral tag forces
the two guards to be A on the left and 0 on the right.

Call a C mobile unless it is a tag or a forced left guard.
Thus $N_C-N_{WC}-N_{AWA}$ counts mobile heads on $P$.
Let $K$ comprise the bounded diagonal $K_{\rm diag}$ and
the first four transition rows. On $P$ its compression
preserves each tag and the number of mobile heads.

* Neither a walk nor a read can involve a tag, because its
  predecessor is W or the other letter would be W. A forced
  guard cannot change inside $P$.
* The $A0C$ turn cannot change a tag since its predecessor
  is 0. A tag at the first position of $CAW$ would have to
  be A and would force the second position to be 0, a
  contradiction. Hence both turns can only change mobile
  heads in compression.

Each mobile head gives at most two walks, one read and two
turns. Consequently $PKP$ costs at least $3-2-3g\ge1/2$
per mobile head for $0<g\le1/6$, and two per active tag.
The kernel consists of the all-data ring and the concatenations
$$
                   W A 0\, b_1\cdots b_d\, A,\qquad d\ge0.      \tag{1}
$$
Indeed successive neutral W's at distance three would force
the same guard to equal 0 and A. There is no constraint on
the bits in (1).

## Eliminating the high tag

Write $V$ for the sum of the four unit transitions in rows
five to eight and their adjoints, $E_\beta$ for the negative
$XY$ sum, and $P_0$ for the kernel just found. All estimates
below are operator norm estimates at fixed $L$, uniform for
$0<g\le1/6$. In the spectral window $|E|\le1$ the complement
of $P$ costs at least $t^{-8}-O_L(t^{-3})$. Every relay
changes a tag to or from B, so $PVP=0$. Schur reduction gives
on $P$, apart from the spectral subtraction,
$$
 PKP+t^2 C_* + t^4 P(\nu N_W+g^4 E_\beta)P + O_L(t^5),
 \qquad C_*=2N_W-PVQ^{-1}VP .                                    \tag{2}
$$
The inverse acts on $1-P$. In fact the off-diagonal blocks are
$t^{-3}V+O_L(1)$ and the high inverse is $t^8Q^{-1}+O_L(t^{13})$.
Thus the errors start no earlier than the indicated order.

The action of $VQ^{-1}V$ from (1) has a simple complete list.
At each W the initial local pattern, including both guards,
is $A W A 0$. The two high intermediates and their possible
low outputs, apart from reversal, are
$$
 \begin{array}{ccc}
 A W A 0 &\longrightarrow B W B 0 &\longrightarrow B W 0 B,\\
 A W A 0 &\longrightarrow A W B A &\longrightarrow A W 1 A .
 \end{array}                                                     \tag{3}
$$
Both high costs are exactly one in units of $t^{-8}$, since
the other W's and their guards are undisturbed. On the way
back the B tag must be removed at that same marker. The
opposite second step cannot act because the guard required
by it is already changed. The diagonal two returns cancel
$2N_W$ in (2). This realizes a source of matched species,
with the source choice stored in a data letter at the tag.
At fixed active tag the two orientations cannot interfere.
No additional ancilla is used.

## The actual mobile tapes and second elimination

For at least two W's take a source with $d$ data to its left
and $l$ to its right. It inserts a head at position $d$ of
the left tape and 0 of the right tape, where positions count
preceding data. In $PKP$ the two heads move independently
between the other frozen guards and the source marker.

* On the left a neutral $WA0$ precedes the tape. Its 0 is
  fixed. The $A0C$ turn acts at position 0. At position $d$
  the head sees the active $W$ with data tag and has unit
  extra cost $N_{CWD}$, with no turn at that end.
* On the right the active tag precedes the tape and stays
  fixed. Its leftmost position has no extra cost. At position
  $l$ the head sees the next neutral $AW$, giving unit cost
  $N_{CAW}$ and the imaginary turn.
* The only other possible $A0C$ in these sectors with a
  mobile C at its end would require another A two steps to
  its left. In the same interval there is just one mobile
  head, and W separates the intervals. The only such A is
  the previous neutral tag. A turn on a frozen A is removed
  by compression. Likewise $CAW$ needs the frozen A on the
  right or a second head in that interval. Neither the
  active tag nor a frozen guard can participate in the
  bulk reads. These statements include empty tapes, where
  both endpoint rules apply at the sole position.

The head costs are three each, and the active tag costs two.
Sharing that two gives four on each path. These are precisely
the [two mobile species](../two_rail_turn_20261219/README.md)
with $a=0,b=1$. The stored tag 0 or 1 affects neither path.
The distinct tag patterns for different source locations or
species prevent mixing in the resolvent. At absorption both
heads must be back at the source endpoints with the matched
species, restoring the two guards.

Now $P_0 C_* P_0=0$. Schur reduction using the bounded gap
of $PKP$ gives the coefficient on (1) at $t^4$,
$$
        \nu N_W+g^4 P_0 E_\beta P_0
          -P_0 C_*(PKP)^{-1}_{P-P_0} C_*P_0 ,                    \tag{4}
$$
with error $O_L(t^5)$ in the unscaled energies. One can first
restrict to $|E|=O_L(t^2)$ by (2). The dependence of the
second inverse on $E$ then costs $O_L(t^6)$ in energy. The
omitted blocks are positive in this window, so inertia at
real spectral parameters compares ordered eigenvalues with
multiplicity. The eliminated components vanish in norm in
the limit. The beta exchange on (1) acts within the payload
only, since it changes any touched data guard.

For two or more W's the negative term in (4) is twice the
[recorded return](../two_rail_turn_20261219/README.md#specification-in-the-physical-tape-basis)
per marker. The factor two accounts for the normalization in
that definition. With one W the same-sector inverse norm
remains bounded by the gap of $PKP$, sufficient for the
[spacing comparison](SPACING.md). Without a W the source
vanishes.

## Band and order of limits

The [spacing proof](SPACING.md) selects $d=n$ against every
other layout for small fixed $g$ in (4), with constants
independent of sufficiently large compatible length.
At $a=0,b=1$ in the [path rank proof](../two_rail_turn_20261219/README.md#a-polynomial-rank-argument-for-every-even-size)
the degree of the first difference is $n-2$ instead of
$n-1$. The paired differences still give all degrees
$n-3$ down to 0, so the pivot list is again distinct,
also when $n=2$.

For $g=t^{1/5}$ the spacing coefficient at $g=0$ is scalar
on every selected data space. Corrections go to zero at
fixed length. In that space the nonscalar terms at $t^4 g^4$
are twice the transfer in (2) of the two-species calculation
plus $i\sum\beta_i\beta_{i+1}$ internally. The error
$O_L(t^5+t^4g^6)$ is smaller. The positive definite transfer
gives $n$ dispersing Majorana chains and the even internal
beta paths are gapped. For fixed small $g$ use the
[exact closure](../two_rail_turn_20261219/EXACT.md) instead
to retain the full transfer. Its symmetric part remains
positive definite, giving the same count with multiplicity.

## Verification and provenance

Codex (GPT-6), 2026-12-19. Analytic proof and independent
implementations of the physical column rules and tape
expectations by the same author. No independent human review.
In this directory with Python 3.10+ and NumPy run
`python3 check.py` and `python3 price.py 12` (about one second
combined). The [column check](check.py) tests every low
column at lengths 4 through 7 for the gap accounting. It
checks the source and exchange on 321 two-marker neutral
columns and every mobile transition on 20,488 corresponding
active columns, with 0 to 5 total payload bits.
The [exact price calculation](price.py) uses the block
continuant of the two-path sum, taking the last diagonal
inverse block by Cramer's rule. It compares to an eigensystem
calculation through nine bits. Use the exact rational price
for large $n$. [Output](checks.txt).
