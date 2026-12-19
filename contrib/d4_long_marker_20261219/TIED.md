# A four-state selector with three reversible guard terms

**[Proved.]** All [fixed-coupling spacing conclusions](FINITE.md)
hold for the following simpler nearest-neighbour Hamiltonian
at each $N\ge1$. In particular (28), (29), physical carrier
order and its Bragg masses hold with the new parameters.
This keeps both mobile species and both reads. It leaves the
low-energy dynamics of the bits open.

## Literal interaction

Take $0,1,A,B$ and the translations of the following three
unnormalized rank-one operators, one per row vector below.
Each contributes $|v\rangle\langle v|$.
$$
 \begin{aligned}
  |v_1\rangle&=\sqrt U|BB\rangle-t|0A\rangle,\\
  |v_2\rangle&=\sqrt U|BA\rangle-t|A0\rangle,\\
  |v_3\rangle&=\sqrt U|AB\rangle+|AA\rangle.
 \end{aligned}                                                    \tag{31}
$$
Add [(11)](WALKS.md), the release
$\epsilon(|1B\rangle\langle A1|+\mathrm{h.c.})$
per bond, and
$$
      (m+\epsilon^2\nu)(N_C-N_{AA})-(w+\delta)N_{AA}.
$$
Split site terms equally. Set
$$
 w=1/4,\quad \delta=\frac{w}{6(N+2)^2},\quad
 m=2w+3\delta,\quad h=l=\delta,\quad z=m+\delta.
$$
Use the entire [price interval](SPACING.md#a-price-and-its-window)
with this $w,z,h,l$. Take finite positive $t,U,\epsilon$ with
$$
 \eta=t^{-1}+t^2/\sqrt U,\qquad
 \xi=\epsilon+\eta/\epsilon^2
$$
sufficiently small for the fixed $N$. For instance $t=\epsilon^{-3}$
and $U=t^6$ work at sufficiently small $\epsilon$. The coupling
hierarchy is still large.

The guard now has three reversible pairs. With walk, reads and
release there are **12** reversible matrix-unit pairs, six
diagonal bond entries and two equal site prices in this basis.
Before the schedule, allowing both diagonal counterterms to
vary, there are eight real controls after fixing the coefficient
of $|AA\rangle$ in the last vector. These are $U,t$, two prices,
$w,h,l,\epsilon$. The term $\epsilon^2\nu$ changes an existing
price. For instance the ratio $\sqrt U t/w$ of $0A\leftrightarrow
BB$ to $A0\leftrightarrow1A$ is unaffected by gradients, shifts
or a common rescaling. The older [one-sided bond](SPACING.md)
has 16 reversible pairs and required $b/a$ small in its
finite-scale proof. Equation (31) has neither its carrier
exchange nor the second $AA$ emission.

## The simultaneous minimum

Use the stacked rows of [the local estimate](LOCAL_ROWS.md),
with metric the diagonal projector onto $BB,BA,AB$ and targets
$tT_f+T_s$ where
$$
 T_f=|BB\rangle\langle0A|+|BA\rangle\langle A0|,\qquad
 T_s=-|AB\rangle\langle AA|.
$$
Fix a carrier output block with $k$ sites. Retain all inputs
regular within it. Projecting off the high stack now just
subtracts the mean on all charged edges **of each output word**.
At $k=2$ this kills every target. At $k\ge3$ let $u$ be the
projected $T_s$ column for $A^k$ and $W$ the projected fast
columns without $t$. The active fast inputs are precisely
$$
       A^{j-1}0A^{k-j}\quad(1\le j\le k),\qquad
       B0A^{k-2},\qquad A^{k-2}0B .
$$
Indeed a run of two or more carriers on either side of the
hole must be all A. A singleton B can be present only at
an end and a pair of such B's would have no emission.

Distinct fast columns use disjoint output words. The first
$k$ have BB occupying $j,j+1$ if $j<k$ and a single B at
$j-1$ if $j>1$. The other two have BBB at the start or
BAB at the end, respectively. Each of the latter has at
least one additional charged edge with zero target. The
distinct columns thus stay orthogonal under projection.
Write $\lambda_j$ for the coefficient of the $j$th hole.
The one-B sector has energy
$$
          \frac12\sum_{j=3}^k |1+\lambda_j|^2 .
$$
The internal B at $j-1$ has targets $-1$ from the left
and $\lambda_j$ from the right. Each end B has just one
charge. A BB at $j,j+1$ has only the target $\lambda_j$
on that pair among $n_j=1+[j>1]+[j+1<k]$ charges, giving
$$
             \sum_{j=1}^{k-1}(1-1/n_j)|\lambda_j|^2 .
$$
The two other inputs have optimal coefficient zero.
In particular $W^\dagger W\ge I/2$. The minimizer has
$\lambda_1=\lambda_2=0$, $\lambda_k=-1$,
$\lambda_{k-1}=-1/2$ if $k\ge4$, and
$\lambda_j=-3/7$ for $3\le j\le k-2$. Thus the residual
is orthogonal to **all** fast columns and has squared norm
$$
  s_k=\min_\lambda\|u+W\lambda\|^2=
    \begin{cases}0& k=2,3,\\
        1/4+(2/7)(k-4)&k\ge4.
    \end{cases}                                                   \tag{32}
$$
The last two holes save more than a bulk hole. This is
the origin of the change in slope at length four.

## Uniform local bounds

Here are the changes needed to [prove (27)](LOCAL_ROWS.md)
with (32). Price both $F$ and $G$ at $t^2$. Use short
blocks through 128 edges. On longer runs use the same
residue-class rule with 32 replacing 16, thus blocks of
32 to 63 edges and joint edge-pair weight at least $31/32$.
Use $13/50$ per long edge in the lower bound. All blocks
have bounded size independent of the couplings and volume.

1. Use the first circuit there with the new rows and **all**
   regular targets. Its generator before division by $\sqrt U$
   has norm $O(t)$. The identical commutator argument projects
   short-block targets, with errors $O(t)$ on nearby $H$ flags
   and $O(t^2/\sqrt U)$ on arbitrary columns. Keep the original
   targets on long blocks.
2. In each $1 A^k 1$ short block with $k\ge3$ use the second
   skew generator
   $$
      t^{-1}\left(\sum_j\lambda_j
       |A^{j-1}0A^{k-j}\rangle\langle A^k|-\mathrm{h.c.}\right)
   $$
   with the two 1's as controls. It preserves every $H$ flag
   and commutes with the leading high rows. Its first commutator
   with the fast target inserts exactly $W\lambda$ alongside $u$
   in the negative target. Indeed the fixed outside 1's bound
   the entire changed string. A fast emission inside it must
   fill its only hole, producing exactly that short block.
   Conversely a projected fast output has a charged edge
   inside its carrier block, so cannot be either rotating
   string on an intersecting interval between 1's. The fast
   target annihilates the all-A string. Disjoint substitutions
   commute since the flank tests and truncated carrier distances
   stop at 1's. These observations include every interior $A0A$
   emission. Higher commutators here and the change of the slow
   target are $O(1/t)$ locally.
3. Discard only the short-block slow target with a zero flank
   after rotation. Its input has a nearby $F$ or $G$ violation.
   Every retained fast column with $k\ge3$ also has such a
   violation. Conversely each regular violation activates at
   least one of the displayed columns upon filling its 0.
   The adjacent-pair coverage retains the required witness
   even on a long block. A nearby high failure is paid by $U$.
   The column and absolute square estimates of (27) therefore
   apply with this $\eta$. On short blocks the high stack,
   projected fast columns and corrected scalar are mutually
   orthogonal by construction.
4. On long blocks first minimize over all high and fast columns.
   Equation (32) gives $s_k>(21/80)(k-1)$ for $k-1\ge32$.
   Next set the all-A amplitude to zero. The projected fast
   bound $I/2$ and the triangle inequality for the raw high
   stack pay a fixed fraction of the high and fast prices.
   Restoring the one slow column costs a bounded multiple of
   its squared amplitude in this latter bound. As in (27),
   take a sufficiently small positive fraction of this second
   inequality and the rest of the first. This leaves $13/50$
   per edge on the all-A input since $13/50<21/80$. All other
   full carrier inputs have a high flag to pay the same share.

This proves the local estimate with the stated changes. It
also bounds the change of every bounded extra term by $O(\eta)$.

## Closing the spacing proof

The paid short cost is now
$$
 f(k)=m-(w+\delta)(k-1)+s_k,\qquad k\ge2.
$$
It has $f(4)=0$, $f(3)=\delta$, $f(2)=w+2\delta$,
and $f(k+1)-f(k)=1/28-\delta>\delta$ for $k\ge4$.
Singletons retain $m-2w-|h|-|l|=\delta$ after entrywise
bounds. Long edges retain $13/50-w-\delta>0$ for $N\ge1$.
Thus the coarse defect payments of [the fixed-coupling
proof](FINITE.md#prices-before-release) all hold with these
constants. Deleted walk and release entries cost
$O(1/t)$ against the local high and fast prices plus identity.
The forbidden words, walk, reads, release rule, and the price
$z=m+f(3)$ have exactly the form needed in (12)–(16) and
(30). The proof from [the bounded-gap rotation](FINITE.md#a-finite-rotation-for-bounded-gaps)
through the physical observables applies verbatim with
$t$ replacing $b$ in the gate bound and $t/\sqrt U$ replacing
$a/\sqrt U$. This proves the claims at fixed finite couplings.

## Reproduction

Run `python3 tied.py` here with NumPy, under one second.
The [script](tied.py) forms all charged rows at $k=2,\ldots,8$,
projects by QR and checks the simultaneous solution, column
norms, short prices and long shares. [Output](tied.txt).
The all-length formula follows analytically from the mean
subtractions. Codex GPT-6, 2026-12-19. No independent review.
