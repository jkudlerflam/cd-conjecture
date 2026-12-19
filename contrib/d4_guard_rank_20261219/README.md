# What remains after imposing the five four-state guards?

**[Proved, local high-return calculation.]** For the
[tied four-state tape](../d4_long_marker_20261219/TIED.md)
one may try to change the cost of short markers by adding
emissions from a *correct* guard into a charged carrier
pair. A three-carrier obstruction holds independently
of the positive high metric. We also compute exactly
the surviving quadratic form from nine such bulk and
end amplitudes on **every** output length for the tied
metric. This is a local result about possible terms
in the high return. It assumes no layout or infrared
selection in a modified model.

Use physical letters $0,1,A,B$ and positive high
pair cost $D$ on $AB,BA,BB$, zero elsewhere. For a
two-site map $T=t T_f+T_s$ into those three charged
states use the nearest-neighbour squares
$(\sqrt U I-T)^\dagger D(\sqrt U I-T)$ of the
[guard calculation](../d4_long_marker_20261219/GUARDS.md#three-eliminations).
Take $U\to\infty$ then $t\to\infty$ at fixed length.
In the first compression every regular word avoids
all three charged pairs. For a full carrier output
interval of length $k$ with inert data on each side,
list one target per word and per charged edge, using
the edge metric $D$ on each fixed exterior. Quotient
by lists obtained by copying one arbitrary high
amplitude of a word to all its charged edges. The
squared quotient norm is the high return. At the
second compression also quotient by the fast columns
of regular inputs. This follows by minimizing over
the high variables and then the fast variables in
the two squares.

We compute the component landing in the specified
output interval. In the tied calculation the needed
fast preimages with a single zero have no other
active fast emissions when the exterior is all 1.
The slow columns can also have components on other
intervals. Those must be added separately for the
whole Hamiltonian.

## Saturation on three sites

There are $2\cdot3\cdot2=12$ edge targets, and
seven high words other than $AAA$. Each high word
contributes one independent column because it has
at least one charged edge. Thus the quotient has
dimension **five**. If the five regular inputs
$$
           0AA,\quad AA0,\quad A0A,\quad B0A,\quad A0B
$$
give independent fast columns there, they exhaust it.
This condition holds whenever these five patterns
are excluded by that local fast map with no other
output blocks. In particular it holds for
$$
        T_f=|BB\rangle\langle0A|+|BA\rangle\langle A0|.
$$
The respective witnesses are the mismatches on
$BBA,ABA,ABB,BBB,BAB$ up to ordering. For $A0A$
the additional $BAA$ target has just one charge.
Changing the positive definite $D$ does not affect
surjectivity. On two sites every charged word has
only one charged edge and the first quotient is
already zero.

Consequently an isolated $1AA1$ dimer with further
ones on both sides has **zero** remaining square
from arbitrary slow rows with inputs $AA,1A,A1$
and outputs $AB,BA,BB$, under this fast rule.
Neither an end emission nor a bulk emission can
give it a separate surcharge at this order. Explicit
diagonal prices, data-data emissions, changes in the
fast kernel or higher-order returns are outside this
obstruction.
## Exact tied response

Take $D=I$ on its support, $T_f$ as above. Set
$u,v,w$ equal to the three slow output amplitudes
in $AB,BA,BB$ order on the $AA$ input, and put
$d=u-v+w$. Set $l$ equal to the $1A\to AB$
amplitude and $r$ the $A1\to BB$ amplitude. All
other rows on these three input pairs are arbitrary.
Use amplitudes $x,y,z$ of the three input words
$A^k,1A^{k-1},A^{k-1}1$ within this interval.
For every $k\ge3$ the component on the full output
interval has squared norm
$$
 \sum_{i=3}^{k-1} c_i\left|d x+
          [i=3]l y+[i=k-1] r z\right|^2,
 \qquad c_{k-1}=\frac14,\qquad c_{i<k-1}=\frac27 .
$$
For $k=3$ this is empty. The map from the nine
independent *target columns* (three per input word)
to the quotient has rank $\min(k-3,3)$. In particular
at $k=4$ one combination ties the bulk to both ends.
For $k\ge5$ the two end columns are orthogonal.

To see this, introduce fast amplitudes $\lambda_i$
on $A^{i-1}0A^{k-i}$. The other possible active
preimages $B0A^{k-2},A^{k-2}0B$ only contribute
on disjoint words with three B's or separated B's.
For each interior single B the edge mismatch at
position $i-1$ has coefficient
$(u-v)x+[i=3]ly-\lambda_i$, for $3\le i\le k-1$.
It costs half the squared modulus. At the last
interior B there may also be the $A1\to BA$
target, absorbed freely by $\lambda_k$. Single B
at an end has just one charge. For adjacent BB
starting at $i$ the target is
$wx+\lambda_i+[i=k-1]rz$ for $3\le i\le k-1$.
Its squared modulus has weight $2/3$ in the
interior and $1/2$ at the end, by subtracting
the mean over three or two charged edges. The
first two BB targets are absorbed separately by
$\lambda_1,\lambda_2$. Every remaining target
has a single charged edge. Minimizing in each
$\lambda_i$ gives the displayed parallel sums
of the two weights. The stated rank follows by
inspection of the resulting rows.

## Reproduction

Run `python3 targets.py` here with SymPy in about
one second. The [exact enumeration](targets.py)
builds all charged edge rows and the high and fast
columns, then compares the complete nine-by-nine
form to the formula at lengths three through six.
[Output](targets.txt).

Codex GPT-6, 2026-12-19. No independent review.
The surviving four-site direction gives a [mobile
trimer](RODS.md). A weak flip of the unguarded data
cancels its contact energy, giving pure hopping with
distance-four exclusion at the first active order.
Its [periodic spectrum](SPECTRUM.md) gives every leading
compact-boson level and the high-density range in which
both charge creation and commensurate locking have
dimension above two.

With the original four-run prices instead, [emitting from
two bits](PAIR.md) gives a two-walker interaction at fourth
order containing every product of switches on both tapes.

At [rounded prices](FULL.md) its matrix of mixed responses
has full rank $n$ for every tape length $n$.

[Uniform control](UNIFORM.md) transfers the fourth-order
free energy and finite-size levels to the physical bond with
finite upper scales, including transverse and longitudinal fields.

For one payload bit the [Ising point](ISING.md) has
an exact field cancellation and a physical thermal
crossover in the moving window.
