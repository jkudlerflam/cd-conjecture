# A restriction on producing long markers from charged carrier pairs

**[Proved for the layer below.]** Suppose single carrier
letters remain freely available and all high processes
act only on carrier-carrier pairs. At the first finite
order a zero-energy run then requires zero energy on
**every** contiguous subrun. In particular this layer
cannot enforce the rule that a four-letter run survives
while each of its three-letter cuts is charged. This
applies to superpositions and includes mixing in the high
sector. The [four-state wall](README.md) uses carrier-bit
inputs and the [five-state long marker](../d5_bond_marker_20261219/README.md)
uses another physical letter with exterior costs. Neither
is subject to this conclusion.

## Precise test

Use open intervals of carriers in inert data, with all
data and single-carrier energies subtracted at zero. No
terms touch the data in this layer. On each consecutive
carrier pair use
$$
                  U D+\sqrt U\,V+W,
$$
where $D\ge0$, $V,W$ are Hermitian and $p V p=0$ for
$p$ the projection onto $\ker D$. The carrier alphabet
can have any finite size. Write subscripts $I$ for sums
over a set of edges, $P_I$ for the projection onto
$\ker D_I$ and $+$ for the pseudoinverse. The finite
operator as $U\to\infty$ at fixed size is
$$
 F_I=P_I(W_I-V_I D_I^+ V_I)P_I .
$$
Indeed $P_I$ lies in every individual low space by positivity.
Thus the order-$\sqrt U$ compression vanishes. The inverse
on the orthogonal complement at bounded spectral parameter
is $U^{-1}D_I^++O_I(U^{-3/2})$ there, giving this form
by the Schur complement.

Assume $F_{\{i\}}\ge0$ on a single bond. This is necessary
if the empty background with zero energy is to compete
with isolated dimers at this order. For any partition
$I=\bigsqcup I_j$ of the **edges**, with vertices allowed
to overlap, one has
$$
               F_I\ \ge\ P_I\left(\sum_j F_{I_j}\right)P_I.       \tag{1}
$$
To see it, for $\psi\in P_I$ minimize
$$
 \langle\psi,W_I\psi\rangle+
 2\operatorname{Re}\langle x,V_I\psi\rangle+
 \langle x,D_I x\rangle
$$
over all $x$. The minimum is the $F_I$ quadratic form.
Giving each part its own independent $x_j$ can only
decrease the answer. The parts have the stated minima
since $\psi\in P_{I_j}$. Taking single bonds first shows
all $F$ are positive semidefinite. Taking one subinterval
and the remaining single bonds proves the claim. For
an entangled zero vector its reduced density on the
subinterval is supported inside the local zero space.

This test concerns the displayed order only. A later
scale using retained short runs, a nonzero carrier energy
at this scale, or a boundary mechanism can change the
conclusion.

## A four-state example with shifted erasures

Use two data letters and carriers A,B. On a carrier bond take
$$
 D=|AA\rangle\langle AA|,\quad V=|AA\rangle\langle BB|+
 |BB\rangle\langle AA|,\quad W=|BB\rangle\langle BB|.
$$
The regular words have no AA. Every BB can create AA. With
no A flank the return cancels $W$. With one A flank the
high word contains AAA and both erasures can return, subject
to the outside no-AA constraint. With both flanks the high
word contains AAAA and only the middle erasure can return.
Consequently $F$ is the no-AA compression of the translates of
$$
 \tfrac12(|ABB\rangle-|BBA\rangle)(\langle ABB|-\langle BBA|)
$$
on triples **except that** the two diagonal contributions
on each ABBA, together one, must be replaced by $2/3$.
Indeed the triple off-diagonal would then produce AA
and is absent. Equivalently sum half the squared amplitude
differences along allowed ABB to BBA moves and charge
$2/3$ per ABBA. An attempted shift to a forbidden word
always comes from ABBA. In particular the two short diagonal
costs are $1/2$ each and their common four-letter extension
costs $2/3$.

### Open-run nullity

For $m\ge1$ carrier sites the nullity on the regular space
is **exactly $m+1$**. Amplitudes are constant on each
connected component of the allowed moves and vanish on
components meeting ABBA. For $k\ge1$ letters A, let
$b_0,\ldots,b_k$ be the B gap lengths, with interior
lengths at least one. A move transfers two B's between
adjacent gaps, leaving each gap parity unchanged.
Conversely, at fixed parities subtract the least allowed
lengths and divide the remainders by two. These are
nonnegative occupations with fixed sum. Moving one unit
to an adjacent gap connects all such distributions.
Any even interior gap can be reduced to two by moving
its excess out, giving ABBA. All odd interior gaps
therefore characterize the surviving components.

Their minimum interior length is one each. For a given
$k$ the leftover $m-2k+1$ is nonnegative, and either
choice of the initial gap parity works when the leftover
is positive. The final parity is then determined. With
zero leftover there is just one choice. Thus for even
$m$ there are two choices for each $1\le k\le m/2$.
For odd $m$ the last $k=(m+1)/2$ has just one choice.
Including the all-B word gives $m+1$ in both cases.

### Verification

Codex GPT-6, 2026-12-19. No independent review. Run
`python3 run_bound.py` here with standard Python 3,
under one second. [Exact fraction script](run_bound.py)
and [ranks](run_bound.txt). For $m=2,\ldots,13$ the
script builds the entire regular return with all shifted
erasures, checks the nullity, and checks positivity of
the two differences obtained by removing either end
bond. The largest regular space has dimension 610.
