# Reducing the physical qutrit interaction

Use [the physical specification](README.md#literal-interaction).
All comparisons here are on each fixed sufficiently long ring.
The whole physical Hilbert space enters the first reduction.
Write $P$ for words satisfying the guard rules $Q_0=0$.
Their C runs have lengths 1, 2 or 3, counted respectively
by $h,a,m$. A neutral word contains no singles or dimers.
Except for the all-bit word these are precisely concatenations
of $00CCC11$ followed by arbitrary, possibly empty, data
strings. Opposite guard values prevent shared sites.

## Eliminating three high penalties

The two operators $D,M$ commute. The first preserves all C
positions and flips only a bit between C and CCC, so neither
bit in a test $d1CCC$ can be changed. Write $R$ for the common
kernel. Also
$$
 Q\ \ge\ \tfrac12 N_{CCCC}+\sum_b N_{CbCCC}+\tfrac x2 Q_0.
$$
Indeed an outgoing $W_1$ needs a failed left test, an outgoing
$W_2$ a failed right test. Each type has at most one move per
such failure. The $X$ term needs four consecutive C's.
The kernel of $Q$ is precisely $P$, which is in $R$.

Write $H_{\rm low}$ for the last two lines of (1).
At $z\to\infty$ the bounded spectrum is governed on $P$ by
$$
 P\left[H_{\rm low}-K U D^+ U
       -V R(R Q R)^+ R V\right]P .                              \tag{2}
$$
The plus denotes the inverse on the positive space, zero
on the kernel. To see this, first eliminate positive $D$.
It has a gap at fixed $K,g,L$. Neither a forward nor a
backward $U$ has an entry within its kernel, as one end
contains five consecutive C's. The $z^4 M$ term has no
off-block entry and the other endpoints are $O_L(z^2)$
or smaller. The order-one correction is therefore just
the $U$ return, with $o_L(1)$ error at fixed other controls.
Eliminating positive $M$ in the remaining space can produce
another order-one term with two $Q$ endpoints. It has zero
row and column on $P$. Finally the $z^2$ gap of $R Q R$
gives the $V$ return, since $PVP=0$ by the forbidden
outputs. These finite-dimensional Schur estimates hold
uniformly over bounded spectral parameters. The eliminated
components vanish and the complementary energies escape
upwards.

## A six-site exclusion from five sites

Fix a word in $P$. Each forward $U$ fills the two left guards
with C, giving a unique long run of length $5+k$, where
$k=0,1,2$ counts consecutive C's immediately before those
guards. A trimer there is impossible by its right guard
rule. Since $D$ preserves C positions, a return to $P$
must undo the last five letters of this run. Any earlier
inverse would leave at least four consecutive C's on its
right. In particular there are no crossed returns at two
different trimers.

The $N_{CCCCC}$ denominator is $1+k$ and all other parts
of $D$ are positive. Thus after division by $K$ the price
$m-U D^+ U$ tends to the diagonal sum of $k/(1+k)$
over the trimers as $K\to\infty$. This uses $\delta\to0$
and the bounded inverse on each image. The $R$ in (2)
is independent of positive $\delta$. All remaining terms
are bounded at fixed $x,g,L$. Hence this next elimination
selects within $P$ the words without $C00CCC$. Denote
the new projection by $P_*$. No neutral word is lost.
The crossing $dC000CC\ldots\to d0C00CC\ldots$ at the
first left guard of a trimer illustrates why this step
matters. The two guard tests alone let a zero species bit
replace the first zero guard.

On $P_*$ the long run has length five. The only possible
extra $D$ projector is on the bit $s$ if the original
configuration contained $C s 00CCC$. On such a contact
the net price is exactly
$$
           K(I-(I+\delta P_+)^{-1})=g(I+Y).
$$
Otherwise it is zero. This determines the entire bounded
part of the $U$ return after compression. The gap growing
as $K$ makes all further corrections vanish.

## The launch and the recorded bit

On a neutral word $V$ acts only by its $x$ move.
It takes $00CCC11$ to $C1CCC11$. Inside $R$ the accessible
words at that site have the form
$$
                       C u CCC r d
$$
with the bit $u$ projected to the negative $Y$ eigenstate.
The $M$ test is absent. The two exterior guards of
neighbouring trimers stay untouched even for empty tapes.
The only failed tests are the central left guard and, for
$rd\ne11$, the central right guard. Thus in this subspace
$R Q R$ is exactly $R_x$. In particular the $W_1$ move
sees probability $1/2$ for $u=1$ and flips $r$, and
$W_2$ flips $d$ at $r=0$. There is no exit to other
high words. The $X$ term needs a fourth C.

Only the inverses involving the central triple can return
to $P_*$. Restoring $00CCC$ requires $rd=11$ and gives
$-x^2 G_{11}/2$, canceled in (1). For the other exit
the same projection factor is $1/2$. The amplitude to
$C s CC s C d$ is
$$
             -\tfrac x2\sum_r B_{sr}G_{rd}=-x^4[s=d].             \tag{3}
$$
All these outputs are legal. In particular the left and
right species agree and the bit just after CC records that
species. The remaining neutral column consists of (3), the price
$x^8\nu m$ and the compressed beta term. The beta term within the neutral space acts on
consecutive payload bits, since changing any guard takes
the output outside $P$.

## The mobile trajectories

Take two or more trimers before the launch. Write the
resulting active interval, including the neighbouring
guards, in the form
$$
 \cdots CCC11\quad l_{<i}\,C a\,l_{\ge i}
       \quad CC s\quad r_{<j}\,C b\,r_{\ge j}\quad 00CCC\cdots .
$$
Here $a,b$ in the display are species bits. Cuts are
zero-based. With two original markers the two outer
triples in this display are the same one on the circle.
The record $s$ stays fixed.

Consider the bounded operator on $P_*$ up to $O_L(x)$,
keeping $g$ small independently of $x$. The limiting
walks and endpoint costs below include every exit from
this active space to that accuracy.

* The walk moves either $C a$ or $C b$ across a payload
  bit, with sign from the species. Its bit spectator
  prevents a dimer or trimer from splitting and forbids
  crossing the recorded bit to the left. On moving left
  through the rightmost 1 of a trimer guard, the trimer
  would lose that guard. On moving right into a zero
  guard one breaks either the guard or the six-site
  exclusion. The flip $F$ also has a bit spectator and
  flips only the next payload bit together with the
  species. At the left head's last cut the next letter
  is C, and at the right head's last cut a zero guard
  cannot be flipped.
* The two $\eta$ terms are $+\eta$ when $i=|l|$ and
  $-\eta$ when $j=0$. A guarded trimer cannot supply
  the adjacent pair for either occurrence. The only
  $C u 00CCC$ contact is $j=|r|$. Hence the $U$
  correction there is $g(I+Y)$.
* The first $V$ move can leave a trimer when $i=0$.
  At the short dimer an apparent additional move when
  the next two bits are 11 produces $d1CCC$ with $d$
  a bit and is killed by $R$. At the trimer the high
  word is $C u CCCC a$, initially $u=1$. Compression
  again leaves the negative $Y$ state at $u$.
  The limiting denominator on $a$ is
  $2I+X/2$, from the run of four, the $C u CCC$ and
  the $X$ term. At $x=0$ the only possible exit is
  the same inverse. Thus the price at this end is
  $-(15g/2)(2I+X/2)^{-1}=g(-4I+X)$.
* To justify this last limit in norm, all parts of the
  high inverse preserve C positions. A four-C run gives
  a lower bound $1/2$ there. The $x$ terms change that
  inverse by $O_L(x)$. The other $V$ moves have norm
  $O_L(x)$ and two such endpoints cost at most
  $O_L(x^2/x)$ even on the remaining positions. This
  also bounds unlisted transitions uniformly for small
  positive $g$.

Finally $3h+2a=8$ on the active space. Its limiting
operator is the sum of the two independent head
Hamiltonians with cost four each, plus their indicated
walks, reads and contacts. At zero mixing the entire
operator on $P_*$ after the ordered eliminations is
$3h+2a+J$ plus the two near prices in the limit $x\to0$.
On general words the walk preserves the counts, with
at most two moves per singleton. Each near price
pattern needs a dimer or a trimer. A trimer supplying
the adjacent pair is excluded by its two guards, so
each type occurs at most once per dimer. Thus the
operator is bounded below by $h+(2-2\eta)a$ there.
It has exactly the neutral kernel. On fixed rings
the positive space stays gapped for small $g,x$.
In the one-marker case the two heads may share a tape.
Only the positive-space gap and a bounded source norm
are needed for that case in a spacing comparison.
