# A local change of basis for the three large guard penalties

**[Proved, uniform in volume.]** Use precisely the
[one-sided guard bond (6)](GUARDS.md) at $r=4/5$,
$c=5/9$, with finite positive scales $U,a,b$.
This note treats its sum of squares. No limit in
the number of sites is used to eliminate a scale.
We give a bounded-range change of basis that retains
the **exact** short-run reward in the regular part
of the leading operator. The large prices and all
local errors are controlled in the configuration
basis, including absolute values of matrix entries.

Throughout take
$$
                \eta=\frac1b+\frac b a+\frac{a^2}{\sqrt U}
$$
sufficiently small. Lengths are in physical sites.
A short run has at most 64 carrier edges, thus at
most 65 sites. All larger runs, including a full
carrier ring on a sufficiently large ring, are long.
Letters at either end of an open run are called its
flanks when referring to the **outside** neighbours.
A paid short run has $k\ge2$ letters A and both
flanks 1. Put
$$
  s_k=2c(k-2)-R_{k-1},\qquad
  R_j=\frac{10}{3}\frac{1-2^{1-j}}{1+2^{1-j}}\quad(j\ge1).
$$
Write the following diagonal prices locally, one
flag for each indicated occurrence:
$$
\begin{array}{c|c}
 H:\ AB,BA,BB&U\\
 F:\ 0AA,A0A,B0A&a^2\\
 G:\ AA0,A0B&b^2\\
 L:\ \text{a carrier edge on a long run}&1 .
\end{array}                                                       \tag{26}
$$
All these tests have bounded support. Arbitrary
decorations and overlapping flags are allowed.

## Local statement

There is a circuit of fixed range and depth with
each gate within $O(1/b+a/\sqrt U)$ of the identity.
In its basis the square sum is
$$
            \sum_{\text{paid short runs}} s_k
                    + \sum_\alpha J_\alpha + \sum_\alpha E_\alpha .
                                                                    \tag{27}
$$
Here and below bounds on families of terms are local.
There are boundedly many per site, of uniformly bounded
range. All implicit constants are independent of
$U,a,b$ and ring size. In particular they can be large.

* Each $J_\alpha$ dominates a nonnegative diagonal
  share of (26). These local shares together pay at
  least a fixed positive fraction of $H,F,G$ and
  **$1/2$ per long edge**. Each $J_\alpha$ is also
  bounded in entrywise absolute quadratic form by
  a constant times the nearby prices, with no
  constant term.
* Each $E_\alpha$ is bounded in entrywise absolute
  quadratic form by $C\eta$ times identity plus
  $C\eta$ times the nearby $H,F,G$ prices. Each
  bounded extra interaction in (6) changes by
  local norm $O(\eta)$ under this circuit.

An entrywise absolute bound by diagonal $D_0$ means
$\sum_{xy}|v_x J_{xy} v_y|\le\langle v,D_0 v\rangle$
for every vector $v$. Local shares may be moved to
neighbouring terms by subtracting them at their origin
and adding them at the destination. This preserves the
sum and only enlarges the fixed support bound. In
particular we can distribute the shares to pay the
price part of all $E_\alpha$ when $\eta$ is small,
retaining any smaller fixed fractions.

## Partitioning the output of the squares

Let $T_i=aT_{0,i}+bT_{1,i}+T_{2,i}$ in the notation
of [the original reduction](GUARDS.md#three-eliminations).
Each square is the norm of the edge row
$D_i^{1/2}(\sqrt U I-T_i)$. Split **output** words by
carrier locations. An edge with nonzero row lies inside
a run. Use one block per short run. For a long run
split its edges into intervals with 16 to 31 edges
and average as follows.

Choose the internal cuts of the run from a uniform
residue class modulo 16, omitting cuts closer than
16 edges to either end. Thus ordinary intervals have
16 edges, and either end has 16 through 31. Each
possible interval has weight $1/16$, using the end
intervals only at the appropriate end. On the all-C
ring use every 16-edge interval with weight $1/16$.
Every edge is covered with weight one. Adjacent
edges are together with weight at least $15/16$.
These are local prescriptions. To test that an
edge is on a long run it suffices to look for 65
consecutive carrier edges containing it. Testing a
possible cut uses only the two distances truncated
at 16. No actual choice of a cut schedule is needed.

For each block $I$ of $k$ carrier sites, let $Q_I$
be the indicated diagonal output condition. Use the
stack of rows
$$
       \big(Q_I D_i^{1/2}(\sqrt U I-T_i)\big)_{i\subset I}
$$
with square weight as above. The output conditions
depend only on carrier positions and commute with the
edge metrics. In specifying a short run we may refine
the two flanks by their actual letters. In particular
this split is exact on every spin configuration.

For each block retain inputs of the $T$ columns only
when regular **within** $I$, meaning no $H$ flag on an
edge of $I$. The zero-hole inputs of $T_2$ then consist
of $A^k$. Each of $T_0,T_1$ fills a single missing 0.
Discard for now the $T_1$ columns with $A0A$ at the
emission. For a short block discard also $T_2$ when
the flanks are not both 1. We justify all discards
in the circuit argument below. Write $D_I x$ in this
note for the **stack** $(D_i^{1/2} x)_{i\subset I}$
on all-carrier words, and $\Pi_I$ for orthogonal
projection off its range in the output stack.

## The two rotations

For a short block define $Y_I$ to be the stack of
weighted targets $(Q_I D_i^{1/2} T_i)_{i\subset I}$
restricted only to inputs regular on $I$, **before**
the other discards. Take $X_I$ the unique solution
$$
       D_I X_I=(1-\Pi_I)Y_I,\qquad
           \operatorname{ran}X_I\perp |A^k\rangle ,
$$
with the flanks unchanged. It exists by the kernel
of the stacked metric, and has norm $O(a)$ since
the list of sizes is finite. Apply the gates
$\exp((X_I-X_I^\dagger)/\sqrt U)$ with the bounded
flank controls in any fixed bounded-depth local
colour schedule. Conjugate each row on both sides
by the circuit, in the convention $F\mapsto V^\dagger F V$.
Multiplication on the output by a unitary preserves
the square.

The leading term of each stack stays $\sqrt U Q_I D_I$
(on words with that carrier pattern). The remaining
order-one and growing target on locally regular inputs
is now $-\Pi_I Y_I$ on short runs, and the original
negative target on long intervals. Indeed the linear
commutator of the leading row with the gates can
act on a locally regular input only by first creating
a charge on the indicated edge. Each $X$ creates its
charges inside a single short run with data flanks.
Consequently only the very same short block contributes,
and $X^\dagger$ kills regular inputs. This proves the
claim. On inputs with a nearby $H$ flag the error
in this identification is bounded by $C a$. The
higher commutators and the changes of target rows
are bounded by $C a^2/\sqrt U$ in local norm, by
finite depth and the Taylor remainder for a matrix
exponential. A fixed enlargement covers the entire
past cone of a row.

For the second circuit, on every $1 A^k 1$, $3\le k
\le65$, rotate the interior between $A^k$ and
$A^{k-1}0$ with skew generator
$$
 \frac{\lambda_k}{b}
 \big(|A^{k-1}0\rangle\langle A^k|-\mathrm{h.c.}\big),
$$
controlled by the two 1's. Define $u_k$ as the
projected $T_2$ target on $A^k$ and $v_k$ as the
projected $T_1$ target on $A^{k-1}0$ with the
factor $b$ removed. Choose the real number
$\lambda_k=-\langle v_k,u_k\rangle/\|v_k\|^2$.
The last BA emission has an unmatched preceding AB
charge, so $v_k\ne0$. The [last-edge minimum](GUARDS.md#residual-square-and-the-lost-bond)
gives
$$
                u_k+\lambda_k v_k\perp v_k,\qquad
                \|u_k+\lambda_k v_k\|^2=s_k .
$$
At $k=2$ the projected target is already zero.

These gates preserve every $H$ flag. They commute
with the complete leading charged rows and the
retained $aT_0$ rows, including their projections
and controls. To see this, each rotation acts within
a string bounded by two fixed 1's. A charged carrier
edge cannot occur in the changed string and cannot
reach it from outside. A $T_0$ input requires $0A$
inside its own block, absent on both rotating strings.
The output has at least two B's there, counted
within its carrier run, since the metric conserves
B number. In both directions the 1's stop all
carrier stretches. Thus if changes are possible in
a row's input and output they occur on the same
disjoint interval, with the same substitution.
This argument includes long-block controls, which
test only the carrier distances up to the nearest
data flanks with fixed truncations.

The $b T_1$ commutator acts on a changed string only
by using the final $A0$, producing precisely the
additional target $\lambda_k v_k$ on $A^k$. The
adjoint direction does not add another leading column,
since $T_1$ kills $A^k$ and its projected outputs
contain a B. All second and higher commutators left
here, and changes of $T_2$, have local norm $O(1/b)$.
The earlier errors on nearby $H$ flags remain supported
on those flags because the gates preserve them.

## Discard bounds at the level of rows

An omitted $T_1$ column on $A0A$ has norm at most
$C b$ and a nearby $F$ flag. An omitted $T_2$ on
a short run has norm at most $C$ and a nearby $F$
or $G$ flag, since a zero flank touches two A's.
Use these discards **after** the rotations. For
a local configuration $x$ set $p(x)$ to one plus
the nearby $H,F,G$ prices. Every error column
just described, including the circuit errors,
has norm at most $C\eta\sqrt{p(x)}$.

Each retained column has norm at most $C\sqrt{p(x)}$.
In fact a $T_0$ emission on a block with at least
two edges either has a preceding carrier or another
A following the pair. The input thus has an $F$
flag. For $T_1$ the analogous alternatives are
a preceding A, a following B or the omitted $A0A$.
With only one edge both projected targets vanish.
All these assertions use regularity within the
block. The leading $\sqrt U$ row needs an $H$ flag.

On squaring, every error matrix entry is bounded
by $C\eta\sqrt{p(x)p(y)}$. Cauchy–Schwarz over the
fixed finite local dimension proves exactly the error
bound in (27). This is why an error estimated only
against the largest energy scale would not suffice.

## Local payments

We now work with the retained rows. Ignoring the
leading charges for a moment, project their target
stack by $\Pi_I$ also on a long interval. In the
unweighted BA, AB, BB coordinates, a target list
is in the range removed by projection precisely
when on each output word all its charged edges
specify the same amplitude. This uses invertibility
of $D_i$ on its charged coordinates. In particular
a target at one charged edge paired with a zero
target at another on the same word is controlled
by the norm of the projected list. This follows
either by applying the difference functional after
inverting the metrics on the charged coordinates,
or by equivalence of norms in the fixed finite
list of block sizes.

For sectors with at least two output B's the following
witnesses give **simultaneous** control of all
nonzero targets times their input amplitudes. There
are no $T_2$ targets in these sectors.

* A $0A\to BB$ with preceding A has a zero AB
  target just before it. With preceding B, erasure
  of the earlier BB of the triple would leave AB,
  an irregular input. When only the following A is
  used, the additional BA cannot be produced by
  $A0\to BA$, since erasure would leave BA on
  the preceding edge.
* A retained $A0\to BA$ with at least two output
  B's has a B directly following its A. This gives
  a zero AB target.

Each specified emission has a unique preimage at
its charged edge. Therefore the squared norm controls
a constant times $a^2$ or $b^2$ for each such
input, as a diagonal form. In the one-B sector the
only retained $T_1$ is at the last edge. When
$k\ge3$ its mismatch with the preceding AB gives
the nonzero projected column $v_k$. On a short
block the remaining $T_2$ column is orthogonal
to it by construction. Thus its exact squared
norm $s_k$ separates off, and all other short
target terms pay the fast prices. The leading
short charge stack is orthogonal to the projected
targets by definition, and pays at least $U(1-r)$
per charged edge. After the scalar removal all
entries are bounded absolutely by the nearby
prices using the same finite-dimensional argument
as for the errors, now without the constant one.

For long intervals the leading charge stack has
**not** been rotated away. Projecting off its range
gives a lower bound. Even minimizing freely over
the last $T_1$ column as well as the high amplitudes
leaves at least
$$
                s_k\ge 2c(k-2)-10/3
$$
on the all-A input of that interval. This follows
from the same last-edge calculation, now an inequality.
As $k-1\ge16$, it exceeds $(3/4)(k-1)$.
For a second bound set this all-A amplitude to zero.
The projected witnesses above control all retained
fast input amplitudes. The raw leading stack is then
bounded by the full row norm plus the sizes of those
targets, by the triangle inequality. Thus the squared
norm pays a fixed fraction of all the fast inputs
and $U$ per charged edge of the interval. Restoring
the all-A column costs at worst a fixed multiple
of its squared amplitude in this second bound,
using $\|u+v\|^2\ge\|u\|^2/2-\|v\|^2$. Combining
a sufficiently small fixed fraction of the second
bound with the first pays all the stated large
prices at a positive fraction and still pays at
least $1/2$ per edge on the all-A input. Any other
all-carrier word in this interval has at least one
charge, which pays the same $1/2$ per edge out of
a fraction of its $U$ price. This proves the long
interval claim. Its absolute matrix bound follows
from the column estimate since every all-A column
here has a long edge.

Finally each $H$ flag has edge weight one, and
each $F,G$ violation in a regular neighbourhood
has its stated witness on the block obtained by
filling that 0 with the corresponding emission.
For a long output at least $15/16$ of the weight
keeps both relevant edges together. If the local
regularity test fails, a nearby $H$ price pays
instead, using bounded overlap and $U\gg a^2,b^2$.
The omitted $A0A$ column of $T_1$ is covered by
$T_0$ at the last two sites of that triple. This
establishes (27). The argument gives a local
allocation since all conditions used depend on
fixed neighbourhoods of the flags.

Codex GPT-6, 2026-12-19. No independent review.

## Reproduction

Run `python3 local_rows.py` here with NumPy, under
one second. The [check](local_rows.py) reconstructs
the full charged stack at sizes 2 through 8, projects
all regular one-hole targets, and checks the simultaneous
orthogonality, short-run residual and fast column rank.
It also enumerates all edge and adjacent-pair weights
on long runs from 65 through 399 edges.
[Output](local_rows.txt).
