# The spacing inequality for the recorded source

Use the notation of [the physical construction](README.md).
For $d\ge0$ set
$$
 H_d=4I-\operatorname{Adj}(P_{d+1})+|d\rangle\langle d|,\qquad
 f(d,l)=\langle d,0|(H_d\otimes I+I\otimes H_l)^{-1}|d,0\rangle,
 \qquad F_d=f(d,d).
$$
The zero-mixing return at one marker, including both records,
is $-2 f(d,l)$ where $d,l$ are its left and right payload lengths.
Set
$$
 \Delta_d=F_{d+1}-F_d,\quad
 \kappa=F_{n+1}-F_{n-1},\quad
 \nu=2F_n-(n+4)\kappa .
$$
All numbers here can be computed by rational arithmetic.

## Strict discrete concavity despite the two varying lengths

**[Proved]** $\Delta_d>0$ and $\Delta_d\le(2/19)\Delta_{d-1}$
for $d\ge1$. For the proof let $l_d(u)$ and $r_d(u)$ be the
diagonal heat kernels of $H_d$ at $d$ and 0, respectively.
Both are strictly increasing in $d$ for $u>0$. Indeed expand
$e^{-5u}\exp((5I-H_d)u)$ in nonnegative walks. At the marked
end $d$ extend the opposite end of the path. At end zero
the extension also increases the old terminal diagonal of
$5I-H_d$ by one. In both cases a new returning walk exists.
Thus $f(d,l)=\int_0^\infty l_d r_l\,du$ is increasing in each
argument.

At any spectral shift $s\ge2$ put $x=s+4\ge6$ and
$p_0=0,\ p_{j+1}=1/(x-p_j)$. The Laplace transforms are
$$
 L_d=(x+1-p_d)^{-1},\qquad R_0=(x+1)^{-1},\quad
 R_{d+1}=(x-R_d)^{-1}.
$$
These formulas include the length-one vertex with its right
potential. The $p_j,R_j$ are bounded by $1/5$. For $d\ge1$
$$
 \frac{L_{d+1}-L_d}{L_d-L_{d-1}}
   =p_{d+1}p_d\frac{L_{d+1}}{L_{d-1}}\le\frac1{20},\qquad
 \frac{R_{d+1}-R_d}{R_d-R_{d-1}}
   =R_{d+1}R_d\le\frac1{20}.
$$
For the first estimate the last ratio is bounded by
$(x+1)/(x+1-1/5)$. The other leg has spectrum above 2, so
integration against its positive endpoint spectral measure
transfers either estimate to differences with the other
length fixed.

Write $\langle l,r\rangle=\int_0^\infty l(u)r(u)\,du$.
Changing one length at a time and using these two estimates,
$$
 20\Delta_d\le
 \langle l_d-l_{d-1},r_{d+1}\rangle
 +\langle l_d,r_d-r_{d-1}\rangle.
$$
The second term is at most $\Delta_{d-1}$. In the first term
replace $r_{d+1}$ by $r_d$ to get at most $\Delta_{d-1}$ plus
an error at most $\langle l_d,r_{d+1}-r_d\rangle\le\Delta_d$,
by pointwise monotonicity. This proves the bound.

## Comparing every layout

With $d_i$ the data count after the two guards and the two
marker sites, $L=\sum_i(d_i+4)$. The rearrangement inequality
for the two increasing lists $l_{d_i}(u)$ and $r_{d_i}(u)$
at each $u$ gives
$$
                 \sum_i f(d_{i-1},d_i)\le\sum_i F_{d_i}.
$$
It follows by interchanging any inverted pair before integration.
Since $2\Delta_n<\kappa<2\Delta_{n-1}$,
$$
 \sum_i[\nu-2 f(d_{i-1},d_i)] +\kappa L
 \ \ge\ (\Delta_{n-1}-\Delta_n)\sum_i |d_i-n| .                 \tag{1}
$$
This applies for two or more markers. A ring with none has
zero bare price and surplus $\kappa L$.
A single marker can put both heads in one interval. Its
bounded inverse and two source norms give a total zero-mixing
energy bounded below by a constant independent of $L$. Thus
its surplus is at least $\kappa L/2$ for sufficiently large $L$.

## Keeping the mixing parameter independent of length

For two or more markers the coefficient at scale $t^4$ in
[the physical reduction](README.md) consists of these prices,
a corrected junction interaction of norm $O(g^2)$ per junction
and the beta exchange of norm $g^4$ per payload edge. The bound
on the correction is uniform in both lengths. There are just
two inserted heads, the inverse is uniformly bounded, each head
has at most one conversion and one turn, and an odd number of
switches cannot return it to the initial species. These bounds
also follow directly from the Neumann series. The beta exchange
is zero on all edges touching a neutral guard after compression.

For a compatible ring compare an imperfect layout to the
$J=L/(n+4)$ uniform ring. Write $D_*=\sum |d_i-n|$ and let
$m$ be the actual number of markers. Then $|m-J|\le D_* /(n+4)$.
Discard the cells of incorrect length, at most $D_*$, and
if necessary at most $|m-J|$ more correct cells, to keep at
most $J$ correct ones. Delete all junction corrections touching
discarded cells and their internal exchange terms. This costs
at most $C_n g^2D_*$ in norm since there are at most
$C_nD_*$ discarded sites. The remaining paths of correct cells
with their internal terms embed disjointly in a uniform
$J$-cell cycle by concatenation, adding at most $C_nD_*$
more cells and edges. Reinstating their terms costs the same
bound. The lowest correction energy of this layout therefore
exceeds the uniform one minus $C_n g^2D_*$. The argument compares
operator minima and places no constraint on the data state.
For zero or one marker the total nonprice terms cost at most
$C+C_n g^2 L$, including comparison with the uniform ring.

Choose $|g|$ sufficiently small at fixed $n$, independently
of $L$. At least half the spacing slack in (1) remains on the
imperfect multi-marker layouts. The zero- and one-marker layouts
retain a positive extensive surplus for large $L$. This compares
the bottoms of the sectors of the order-$t^4$ operator. The
entire uniform data band need not lie below every competing
minimum at fixed $g$ as $L$ grows.

## Check

Codex (GPT-6), 2026-12-19. Analytic proof. Numerical values in
[the finite checks](check.py) are only illustrations. An open
interval of supporting slopes between $2\Delta_n$ and
$2\Delta_{n-1}$ can be used with the corresponding price and
a sufficiently small adjustment of the cutoffs.
