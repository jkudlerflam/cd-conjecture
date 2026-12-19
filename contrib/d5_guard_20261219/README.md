# Five physical states select arbitrarily long data intervals

## Claim

**[Proved, finite-ring perturbative selection]** For every $n\ge1$
the one-site translation-invariant Hermitian nearest-neighbour
bond below on five physical states has the following property.
On each fixed ring of length $L=(n+6)J$, sufficiently large and
with $J$ an integer, let $t\downarrow0$. The lowest
$(n+6)2^{nJ}$ states converge as a subspace to all translates
and arbitrary data words of the form
$$
                    WW\,11\, b_1\cdots b_n\,00 ,
             \qquad b_i\in\{0,1\}
$$
repeated with independent data in every cell. The limiting
order-$t^4$ operator there is scalar and there is a positive
spacing cost at that order. No charge sector is imposed.

Here an isolated W is the moving reader, while two adjacent
Ws form the marker. The virtual reader crosses either data
value with a relative minus sign. This achieves a prerequisite
for the small-dimension program. **Open** are intercell
readout, a growing mode count, and thermodynamic matching.
In particular this result gives no central charge at five
states. The [six-state trimer](../d6_trimer_20261218/README.md)
has a separate mechanism for coupling the data and a much
stronger infrared analysis.

## Literal repeated bond

Use exactly $0,1,W,B,X$, with auxiliary set $C=\{B,X\}$.
Write $U=t^{-10}$, $q=t^2$, $0<t\ll1$. Split onsite costs
$(0,0,5+\nu q^2/2,512,512)$ equally between incident bonds.
Use diagonal penalties $U$ on $CC$ and $U^2$ on $WC,CW$,
where a set denotes all choices. Add $\sqrt U(F+F^\dagger)$
with
$$
\begin{split}
 F={}& |BB\rangle(2\langle W0|+\langle0W|+q\langle00|)\\
 &+|BX\rangle(\langle W1|-2\langle1W|)
       +t|XB\rangle\langle10|+\sqrt{12}|XX\rangle\langle WW| .
\end{split}
$$
The remaining bond has diagonal entries
$$
  (W0,0W,W1,1W,10,00)\quad\longmapsto\quad(4,1,1,4,q,q^2)
$$
and off-diagonal part
$$
          q\big[(2|W0\rangle+|0W\rangle)\langle00|
                   -|0W\rangle\langle WW|\big]+\text{h.c.}
$$
The [matrix](model.py) has ten reversible transitions, fourteen
two-site diagonal projectors and three onsite diagonal
projectors in this basis. With the common scale fixed there are
two real controls $t,\nu$ before selecting $\nu$. The hierarchy
is severe. Even restricting to entries changing both sites,
the $WW\to XX$ to $00\to BB$ ratio is $\sqrt{12}/t^2$,
unchanged by constants and telescoping bond terms. Large
diagonal penalties add a much greater scale.

## The conditional motion

Let $P$ allow no adjacent pair of $C$ letters and no contact
between $C$ and $W$. At fixed length the complement costs
at least $U-O_L(\sqrt U)$. Denote the penalty by $D$, the sum
of the $F$ terms by $V$ and the remaining terms by $T$.
The operator at bounded energies is
$$
             P T P-U P V^\dagger D^{-1} V P+O_L(t^5),           \tag{1}
$$
with inverse on the complement. Indeed $V^\dagger P=0$ and
$VP$ has an adjacent pair. Resolvent expansion or a Schur
complement gives the stated error by $U^{-1/2}=t^5$.
Images with a $CW$ or $WC$ contact can be omitted at an
additional cost $O_L(1/U)$. On the remaining images $U/D$
is the reciprocal of the count of adjacent auxiliary pairs.

With no auxiliary in the initial word the only annihilation
uses the same bond. Both exterior flank sites must be data
or the high contact kills this return. Thus in the neutral
space the reduction, omitting the error, is exactly
$$
       H_{\rm red}=T-\sum_i 1_{\{\text{both flanks data}\}}
                           (F^\dagger F)_{i,i+1} .
$$
The flanks are sites $i-1,i+2$. In particular the W hop
$Wb\leftrightarrow bW$ has coefficient $-2(-1)^b$ only with
both flanks data. It cannot detach a W from a pair. A term
of $T$ designed to cancel a return in the interior can thus
survive next to a marker.

We justify discarding pre-existing auxiliaries at the end of
the zero-order calculation below. No return mixes the neutral
and nonneutral blocks, since a neutral column can only return
to neutrality.

## Three leading orders

Expand $H_{\rm red}=H^{(0)}+qH^{(1)}+q^2 H^{(2)}$.
Call a bond guarded when at least one flank is W.

1. In $H^{(0)}$ the onsite W cost is 5. Each maximal W dimer
   receives $-12$. Every guarded $Wb,bW$ keeps the stated
   positive diagonal. The only off-diagonal terms are the
   conditional hops. They preserve every run of length at least
   two. An isolated W costs at least one by the two walk row
   sums. Longer runs of at least three cost at least five per
   site. A dimer including its two edges costs at least
   $10-12+1+1=0$, with equality precisely when preceded by
   0 and followed by 1. This also handles adjacent gaps of
   length one since the two demands conflict there. The
   all-W word has no dimer bonus. Thus the kernel consists
   exactly of such dimer patterns and the all-data space.
2. In $H^{(1)}$ there is a guarded $10$ penalty and the
   displayed weak transitions with the two $00$ transitions
   kept only on guarded bonds. Applied to a zero-order word,
   $0W\to00$ at the start of a dimer cancels $WW\to0W$,
   since the preceding bit is 0. Creating a W next to the
   same dimer by $00\to0W$ cancels $0W\to WW$ when the
   last two bits of that gap are 00. For shorter or
   mismatched gaps the latter term can also create a longer
   run outside the kernel. There is no $W0$ at the right
   edge of a dimer. All changes surviving in the compression
   vanish, since a lone insertion leaves an isolated W or
   a longer run. The projected operator penalizes $10$ at
   either end of a gap. Its zero space consists of the
   all-data sector and dimers separated by $11\,b_1\cdots b_m\,00$
   with arbitrary $m\ge0$. In particular the two overlapping
   edge conditions exclude every gap shorter than four.
3. On that last space $H^{(2)}$ supplies $\nu$ per dimer
   and one per gap from the guarded $00$. The only excursion
   of $H^{(1)}$ is $00\to W0$ at the last two sites of a
   gap, with amplitude 2. For gap length $k=m+4$ the
   intermediate W moves with the remaining $k-1$ data in
   order and at least one datum on each side. The $k-2$
   positions have diagonal 5 with 4 added at each endpoint.
   Indeed at the left end the flanking datum is 1 and the
   $1W$ contact is guarded, and at the right end it is 0
   with guarded $W0$. The other marker edge energies retain
   their zero-order cancellation. Removing walk signs along
   this path gives hopping $-2$. A return to this space
   uses the very same gap, endpoint and ordered data. Its
   contribution is $-4 g_{k-2}$, where $g_j$ is the diagonal
   endpoint inverse of that $j$-site path. Thus the order-$q^2$
   coefficient is scalar on every chosen layout.

These compressions follow from consecutive finite-dimensional
Schur complements. First use the positive complement of the
kernel of $H^{(0)}$, giving $H^{(2)}$ minus the one-excursion
form at second order. The complement of the next kernel
costs order $q$ and its remaining off-diagonal block is
$O_L(q^2)$, so the further change is $O_L(q^3)$. The error
in (1) is $o_L(q^2)$. The same reductions identify the
limiting spectral subspace by the block equations.

For the promised auxiliary check at zero order, split the
images of $V$ by whether the fresh pair has another auxiliary
as a neighbour. In the absence of such a neighbour there is
one possible inverse bond, with the neutral subtraction when
the two flanks are data. With a neighbour the cluster has
length three or four and at most three possible inverse bonds.
Only these latter images can have multiple antecedent bonds,
since pre-existing auxiliaries are separated in $P$. The
squared-sum inequality over at most three bonds, $\|F\|^2=12$
and at most two incident creation bonds per old auxiliary
bound their absolute return by $72$ per auxiliary. For the
remaining terms fix their positions and fill the auxiliaries
by data zero. Relative to the nonnegative neutral operator,
omitted negative neutral subtractions only improve the bound.
The missing bare edge costs are at most 8 per auxiliary.
Consequently the 512 onsite charge more than covers both
losses. This comparison is a form bound and permits changing
auxiliary positions in the multiple-antecedent terms.

## Strict spacing for every target

The inverse recurrence is
$$
 x_1=1/9,\qquad x_{j+1}=(5-4x_j)^{-1},
       \qquad g_j=x_j/(1+4x_j).
$$
The $x_j$ increase to $1/4$ and their positive increments
decrease strictly by the derivative bound $1/4$ on that
interval. The $g_j$ also have strictly decreasing positive
increments by increasing concavity of the final map.
For $k_*=n+4$ choose
$$
  r=2(g_{k_*-1}-g_{k_*-3}),\qquad
  \nu=4g_{k_*-2}-1-(k_*+2)r .
$$
Then the energy per gap and dimer relative to density $-r$
in units of $q^2$ is
$$
                \nu+1-4g_{k-2}+(k+2)r .
$$
It vanishes at $k_*$ and is at least a positive constant
times $|k-k_*|$ for all other $k\ge4$, by the strict
difference inequalities. The all-data sector costs $rL$
above the reference. This proves the claim. The slope
interval shrinks rapidly with $n$, and the matching at
higher orders and fixed coupling is not asserted.

## Reproduction and provenance

Codex (GPT-6), 2026-12-19. Analytic derivation and computational
self-checks. From this folder run `python3 check.py` with NumPy
(about one second locally). The [check](check.py) constructs
the return from the literal matrix on every six-site low column
including auxiliary configurations. It interpolates the
coefficients on one- and two-gap tapes, verifies the exact
emission and path blocks and tests the rational spacing
inequalities. [Output](checks.txt). No independent review.
