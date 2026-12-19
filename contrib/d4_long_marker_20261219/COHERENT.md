# Passing a carrier through a long marker with a displacement

**[Proved, fixed-ring successive limits.]** A modification
of the [four-state guard bond](GUARDS.md) gives a
nonzero matrix element between
$$
                    B1AAAAA\quad\text{and}\quad AAAAA1B.
$$
It also couples both words to the longer run of seven
A's. The passage moves the five-run two sites left.
There is no assertion of coherent transport within a
sector of fixed tape lengths. At zero contact this
construction selects exactly the guarded five-runs.
The earlier four-run parameters and release calculation
are specific to the other guard rule.

## Specification

Use (6) with $K=0$, $r=4/5$, $c=5/9$,
$p=1/3$, $m=116/63$ and
$$
\begin{aligned}
 T={}&a|BB\rangle(\langle0A|+\langle A0|)
           + b |BA\rangle\langle A0|\\
     &+ c(|BA\rangle-|AB\rangle)\langle AA|
           +u|AB\rangle\langle B1|+v|BA\rangle\langle1B| .
\end{aligned}                                                     \tag{17}
$$
Use the same limits $U,a,b\to\infty$ in order,
with fixed real $u,v$. This adds two adjustable
contacts. Generically (17) with the square and
counterterms of (6) uses 18 reversible pairs, eight
diagonal bond entries and two equal site prices.
The ratio of carrier exchange to the conditional
$AA,BA$ flip is of order $\sqrt U$ with $a,b$
fixed. Here the flip is compared with the flip
of the same site when its neighbour is the data
letter 0, removing one-site gradients. This is a
large hierarchy.

## What survives the fast terms

Use the [three eliminations](GUARDS.md#three-eliminations).
The first fast row now emits BB from either 0A
or A0. In its kernel the corresponding two
amplitudes sum to zero whenever the high BB has
a neighbouring A. This follows from the zero
target at the additional AB or BA charge, with
an irregular preimage counted as zero. In particular
for an all-A interval with one letter replaced by
0, the preimages for consecutive replacements have
opposite amplitudes whenever a third A is available
on a flank of the pair.

In the next test the target BA from $A0$ still
forces $AA0$ and $A0B$ amplitudes to zero because
of the additional AB. Hence $A0A$ vanishes by the
first test on the last two sites, relating it to
$AA0$. The first test then kills $0AA$ by the same
relation. For $B0A$ the output BBB from the last
pair must match the output from the first pair.
The only other regular possibility is $A0B$,
already excluded. This argument also works if
exterior letters remove an alternative. Conversely
on all [guarded words (7)](GUARDS.md#whole-finite-energy-operator)
every fast emission creates only one charged edge.
Thus the final word space is exactly unchanged.

## End-to-end coefficient

In a block with $k\ge3$ carrier sites and one B on
that run, write $y_{j,L},y_{j,R}$ for targets on
edge $j$ at BA and AB respectively. The high amplitudes
are $x_j$ for B at site $j$. Edge $j$ tests
$(x_j,x_{j+1})-(y_{j,L},y_{j,R})$ with metric
$\left(\begin{smallmatrix}1&-r\\-r&1\end{smallmatrix}\right)$.
After minimizing over $x$, only the differences
$z_j=y_{j,R}-y_{j+1,L}$, $1\le j\le q=k-2$, matter.
Their metric is
$$
    G=(1-r^2)(2I-rA_q)^{-1}
$$
with $A_q$ the open-path adjacency matrix. Indeed
for the difference map $J$ the compatible edge
lists are exactly $\ker J$. Minimizing the block
metric $M$ at fixed differences by Lagrange
multipliers gives $(JM^{-1}J^t)^{-1}$, the displayed
matrix by multiplication.

The first fast correction in (10) has target BB,
absent here. The second can now vary the BA targets
only with alternating amplitudes, by the first
test applied to the position of the replacement
zero. On a run flanked by guard 1 these preimages
are all regular and their alternating sum belongs
to the first kernel. The additional BA row can
thus subtract an arbitrary multiple of
$s_j=(-1)^{j-1}$ from $z$. The remaining metric is
$$
                    H_q=G-\frac{Gs s^tG}{s^tGs}.                  \tag{18}
$$
This includes $H_1=0$. For two-site runs take the
empty metric.

At $u=v=0$ this gives the entire square on regular
guarded words. Each marked run has difference vector
$-2c\mathbf1$ times the corresponding input amplitude.
The guard 1 on both sides ensures that an
auxiliary with a single 0 inserted among these A's
has no competing multi-charge targets. Other emissions
outside the run are on single-charge edges and can
be matched independently by their high amplitude.
A replacement with an interior zero identifies the
run and surrounding input uniquely, so the independent
minima are attained together. Distinct marked runs
give distinct high blocks since the other runs retain
their original carrier species. On the all-A ring
the constant edge targets are already orthogonal
in the edge metric to every high site column by
telescoping. The alternating correction there is
absent for odd size and orthogonal to the constant
targets for even size. Thus the all-A ring costs
$pL$.

For nonzero contacts consider the restriction of the
limiting matrix to three words, with only data 1
outside the indicated window and at least two exterior
sites. In window order take
$$
              A^k,\quad B1 A^{k-2},\quad A^{k-2}1B ,
                       \qquad k\ge4 .
$$
In the common one-B high block the three difference
columns are exactly
$$
              -2c\mathbf1,\qquad u e_1,\qquad -v e_q .
$$
The shorter runs also contribute their ordinary
self energies in separate blocks. The contact at
the outside of an isolated B facing two exterior
data sites produces only one charge. Thus the
three off-diagonal entries are precisely the three
pairings of the displayed columns in (18). In
particular at $k=7$ they are
$$
           -16u/41,\qquad 16v/41,\qquad 87uv/2870 .               \tag{19}
$$
The diagonal increments on the second and third
words are $264u^2/1435$ and $264v^2/1435$.
These are entries of the limiting Hamiltonian.
The three-state subspace need not be invariant.
The competing releases in (19) enter one power
of the small contact earlier than the passage if
$u=v\to0$.

## Five-run selection at zero contact

For $k=1$ let $R'_1=0$. For $k\ge2$ put
$$
 R'_k=2c(k-1)-4c^2\mathbf1^tH_{k-2}\mathbf1 .
$$
The open-run price is $m+p(k-1)-R'_k$. The
[rational calculation](coherent.py) gives zero
at five and at least $1/5$ for every other $k$
through eleven. For $k\ge12$ the unprojected
reward is $R_k\le10/3$ by the [end calculation](README.md#uniform-estimate-on-every-run).
In (18), $G\ge I/10$ and
$|\mathbf1^tGs|\le9/10$. For the latter bound,
$G\mathbf1$ has entries
$$
 \frac{1+r}{2}\left(1-\frac{t^j+t^{q+1-j}}{1+t^{q+1}}\right),
                     \qquad t=1/2.
$$
Substitution proves the formula. Its nonnegative
superlevel sets are intervals, and over any interval
the alternating sum has magnitude at most one.
Integration up to its maximum gives the bound.
Thus $R'_k\le10/3+10/(k-2)$, giving the same
gap bound for every remaining length. This proves
selection without fixing the sector. The [walk
and reads](WALKS.md) can also be retained at zero
contact when $2w+|h|+|l|<m$, by the identical
row-sum argument.

## Checks

Run `python3 coherent.py` with NumPy installed for
the shared module, about one second. The [script](coherent.py)
checks the full simultaneous kernel equations by sparse
integer elimination at lengths 5–8. It compares (18)
with the rational minimum in the original edge coordinates
at lengths 3–9, including both end contacts, and checks
the finite price list. [Output](coherent.txt).

Codex GPT-6, 2026-12-19. No independent review.

With new prices and both contacts equal,
[the two-sided spacing proof](BOTH.md) selects every
prescribed tape length and controls the mobile
one-marker competitor.
