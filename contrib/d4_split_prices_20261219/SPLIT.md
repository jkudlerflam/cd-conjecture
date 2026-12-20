# Two simultaneous releases and a surviving central trimer

**[Proved, unrestricted fixed-ring high limits.]** On four
physical states a one-site translation-invariant Hermitian
nearest-neighbour bond has a leading release
$$
                   1AAAAA1\ \longleftrightarrow\ B1AAA1B .
                                                                    \tag{3}
$$
The positions of the three central A's do not change.
The emitted B's can walk on separate tapes. At this order,
from layouts consisting of bits and five-runs, **all**
off-diagonal entries other than (3) vanish. In particular
there is no competing launch of two heads onto the same
tape from a marker separating distinct tapes. The carriers
in (3) are single letters, with no assumed internal species.

## Microscopic bond

Use letters $0,1,A,B$, site projectors shared evenly on the
bonds and cyclic sums of the displayed terms. Write $N_s$
for the count of a word $s$, and $T(p,q)$ for the Hermitian
exchange of two words with coefficient one in each direction.
Use the [coherent guard](../d4_long_marker_20261219/COHERENT.md)
at **zero** contacts. Explicitly set
$$
 \begin{aligned}
 D&=N_{AB}+N_{BA}+N_{BB}-\tfrac45 T(AB,BA),\\
 C_0&=a|BB\rangle(\langle0A|+\langle A0|)
       +b|BA\rangle\langle A0|+
              \tfrac59(|BA\rangle-|AB\rangle)\langle AA|,\\
 m&=80/63,\qquad p=10/21,\qquad d=20/189,\\
 V&=T(A1,1B)+T(1A,B1).
 \end{aligned}
$$
Use $D$ as a single bond in the square below. In the
following formulas sums are over translates and all
products in a square are on one bond. The interaction is
$$
 M\left[(\sqrt U I-C_0)^\dagger D(\sqrt U I-C_0)
           +m N_A+(p-m-10/9)N_{AA}\right]
                  +\sqrt M\,\epsilon V+K .                       \tag{4}
$$
Here $K$ is any fixed bounded Hermitian bond, e.g.
$$
 \begin{aligned}
 K={}&m_B N_B-w\sum_{x=0,1}T(Bx,xB)+
            u(5(N_A-N_{AA})-N_A)/2\\
   &+(2\epsilon^2/d+\epsilon^4 q)(N_A-N_{AA}),\qquad
                   m_B>2w>0,\quad u>0 .
 \end{aligned}                                                     \tag{5}
$$
Take $U,a,b,M$ to infinity successively at fixed ring length
$L\ge12$, then work at small positive $\epsilon$. In particular
$m N_A$ is **not** a price on both carrier letters. This
evades [the common-price inequality](README.md). The
hierarchy remains large. For instance $AB\leftrightarrow BA$
and $A1\leftrightarrow1B$ differ by $4\sqrt M U/(5\epsilon)$
in magnitude, independently of additive constants, overall
scale or bond gradients.

## High spaces

The first three limits give the [guarded words](../d4_long_marker_20261219/GUARDS.md#whole-finite-energy-operator)
without $AB,BA,BB,0AA,AA0,A0A,B0A,A0B$. At fixed $M$
the coefficient multiplying $M$ has independent prices
$f(i)$ for maximal A runs. Changing the site price of B
does not enter the high inverses. From [the coherent
run formula](../d4_long_marker_20261219/COHERENT.md#five-run-selection-at-zero-contact)
subtract $(5-i)/7$ from each of its open-run prices.
In particular
$$
  f(1)=m,\quad f(2)=40/63,\quad f(3)=0,\quad f(4)=d,\quad
       f(5)=0,\qquad f(i)\ge 1/5\quad(i\ge6).
$$
A full A ring costs $pL$. Isolated B's are free at this
scale. Let $P$ select the guarded layouts with only threes
and fives among the A runs, allowing any isolated B's.
Let $F$ be the sum of these run costs on guarded words.
The release $V$ has zero compression there. Indeed removing
one A shortens a run at an end. Adding one A replaces a
neighbouring B by a bit on one side and on the other
side either creates an isolated A or lengthens one run.
All resulting lengths are odd singleton or positive
even lengths of positive price. Keep only moves allowed
by the guards throughout. Thus the bounded operator is
$$
        PKP-\epsilon^2 PV F^+ VP,                                \tag{6}
$$
with $F^+$ the inverse on $1-P$ inside the guarded space.
The fixed-ring error after the first three limits is
$O_L(M^{-1/2})$ by Schur inversion, since the leading
off-block size is $O_L(\sqrt M)$ and the gap is order $M$.
Formula (6) includes the sectors with multiple moving heads.

## All columns from neutral layouts

Call a layout neutral when there are only bits and A
five-runs. Let $r$ be their number and $s$ the number
of bit gaps of length one, with zero for the all-bit
ring. Such a gap shares a compulsory 1 between two
markers. In $V$ each of its two releases is blocked
by $AB$ or $BA$. At every nonshared end the release
is allowed. It puts B on the old guard, leaves a new
guard 1, and does not violate $A0B$ or $B0A$ because
any other A run has its own guard. There are exactly
$2r-2s$ such moves, each with denominator $d$.

On the next step a return to $P$ must fix the unique
four-run. Restoring length five requires the single
B at the same end, giving just the reversal. For a
further shortening, the same end is now blocked by
$BB$. Only the opposite end is possible and only if
its guard was also unshared. It gives (3) in either
order. In particular for (5) the whole column of (6)
on a neutral word is
$$
  (2s\epsilon^2/d+\epsilon^4 q r)|{\rm word}\rangle
   -\frac{2\epsilon^2}{d}
       \sum_{\text{both guards unshared}}
                   |{\rm word\ after\ (3)}\rangle .               \tag{7}
$$
The emission leaves exactly the same three central
sites and no additional data condition. For example
a gap of length two can emit on either of its ends.
No assertion is needed about simultaneous emission
on different markers for this column.

In matrix units before sharing site terms, (4)–(5)
have **13 reversible pairs** for generic parameters.
In the square, count one $AB,BA$ pair, two from the
BB row, two from the BA row after multiplication by
$D$, and two from the AA column, then $0A,A0$ and $A0,AA$ in the finite square. The
$0A,AA$ entry vanishes by orthogonality of the BB
row to both AB and BA. These nine include no pair
with a bit 1 or a singleton B.
There are two release and two walk pairs, with
$B1,1B$ distinct from either release. The count is also
checked in [the exact test](check.py). The independent
controls as displayed, in units fixed by $m$, are
$U,a,b,M,\epsilon,m_B,w,u,q$. None of the high limits
has a uniform error in volume asserted here.

Codex GPT-6, 2026-12-19. Analytic reduction. No independent review.

## Reproduction

Run `python3 check.py` here with assertions enabled,
standard library only, about 0.2 seconds. [The output](check.txt)
lists the support at a sample with nonvanishing couplings.
The test then compares all neutral release columns (7)
by enumeration of every anchored neutral placement with
a marker on rings of length 12 through 19. The all-bit
column vanishes directly.
