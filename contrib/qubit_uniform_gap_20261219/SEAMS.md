# Matching the $g-1$ extra levels by averaging over ring cuts

## Joint spectrum law

**[Proved]** Use the [physical resonance parents](README.md)
with $1<g=\gcd(m,L)<m$. For the positive eigenvalues in increasing
order including multiplicities,
$$
 E_j\asymp
 \begin{cases}
 \min(1,L r^2)\, r^{2p}/L^2,&1\le j\le g-1,\\
 r^{2p}/L^2,&g\le j\le J
 \end{cases}                                                     \tag{1}
$$
for every fixed $J$ and all sufficiently large $L$ and sufficiently
small $r>0$. Constants can depend on $m,k,J$. The crossover
variable $Lr^2$ reconciles the extra fixed-ring power with the
thermodynamic inverse-square exponent. The two exact ground
vectors on these rings are excluded.

The [lower bound and count](RINGS.md) give all required lower
estimates. For any fixed number of upper estimates at the ordinary
scale take that many distinct ring momenta within $C_J/L$ of
$\arg u$ in the [dressed wave construction](../qubit_wave_20261218/README.md).
The proof there uses only this distance. Each projection onto the
chosen character retains the normalized singles, and distinct
momenta give mutually orthogonal trials without cross energy.
The momenta are nonzero for large $L$. Thus it suffices to obtain
$g-1$ trials of energy $O(r^{2p+2}/L)$ when $L r^2$ is smaller
than a sufficiently small fixed constant.

## Dimensionless cut average

Put $a=p-1$, $D=2^a$ and take $L>4D$. Use the rotated physical
coordinates of [the weighted comparison](README.md). For each
nontrivial $g$th root of unity $\zeta$ the desired singleton
amplitudes are $\zeta^i/\sqrt L$. Use the form
$$
 x_\varnothing=0,\qquad
 x_T=L^{-1/2}\alpha^{|T|-1} y_T\qquad (T\ne\varnothing).
$$
For any signed short arc $i\to j$ of length $d$ define the defect
on $T$ containing both endpoints by
$$
 R_{ij}(T)=y_{T\setminus j}
             -u^{-d} y_{T\setminus i}+(u^{-d}-1)y_T.            \tag{2}
$$
Changing orientation only multiplies by a phase.
At $d=1$ the physical row equals
$r(1+ih)\alpha^{|T|-2}R_{ij}(T)/\sqrt L$.

On a cut ring lift all indices consecutively to integers,
and for $s=0,\ldots,m-1$ use
$$
 f_s(j)=\frac{1}{1-u^{s-j}/2}.
$$
For a fixed lift the products $\prod_{j\in T} f_s(j)$ solve
(2) for every pair with its lifted separation by subtracting
one from the reciprocals. Choose coefficients $c_s$ with
$\sum c_s f_s(j)=\zeta^j$ for all integers $j$. The $m$ columns
are independent by the geometric series because the Fourier coefficient
of each residue of powers is a positive sum of powers of
$1/2$ and $u$ is primitive. Also $\zeta^m=1$. Thus the
coefficients are bounded in terms of $m,k$ alone.
Average these linear combinations of products over the $L$
cuts, giving $y^0_T$. Singletons equal $\zeta^j$ without any
cut dependence since $\zeta^L=1$. For every arc of length
at most $D$ in magnitude,
$$
          |R^0_{ij}(T)|\le C^{|T|}/L.
$$
Only cuts lying on that arc can contribute. All factors have
modulus at most two. This includes resonances, where (2)
compares the two deletion values without a $y_T$ term.

## Correction and support

Construct $y_T$ by increasing size. Unless $T$ contains a
nonresonant pair at distance at most $D$, keep $y^0_T$.
Otherwise choose a shortest such pair, breaking ties arbitrarily,
and set its row (2) exactly to zero by solving for $y_T$.
The nonzero divisors $1-u^{-d}$ are bounded away from zero
at fixed $m$. Induction on size gives
$$
   |y_T-y^0_T|\le C^{|T|}/L,\qquad
   |R_{ij}(T)|\le C^{|T|}/L \quad (|d|\le D),                  \tag{3}
$$
enlarging $C$ once to absorb the two child terms.

Here is the support improvement needed for summing these errors.
Join the elements of $T$ at circular distance at most $D$.
Let $b(T)$ be the number of connected components and
$s(T)=|T|-b(T)$. Then a **nonzero nearest row** requires
$$
                    s(T)\ge p,\qquad |T|\ge p+2 .               \tag{4}
$$
In particular this counts the total number of connections in a
spanning forest. It does not assume the affected sites all
belong to one component.

To prove (4) start with the nonzero row and repeatedly descend
to a smaller set while the tested pair is nonresonant of
length at most $D$. Its length $l$ bounds the chosen pair
length from above. The pairs must be different. A nonzero
descendant always exists, with one site deleted from an
edge of length at most $D$ and with new tested length at most
$2l$.

* For disjoint pairs the operations solving (2) for $y_T$
  are fixed linear combinations of deletions. They commute
  when applied on the two pairs. If the opposite pair has
  zero row after each of the four single deletions then both
  values for $y_T$ agree by doing both deletions in either
  order. Thus one tested row on a smaller set is nonzero.
* For intersecting pairs orient them as $i,j$ and $j,l'$
  in a lift through their common site, putting $S=T\setminus
  \{i,j,l'\}$. Write $w=u^{-(j-i)}$, $z=u^{-(l'-j)}$.
  The two smaller pair rules if exact give
  $y_{Sij}=(y_{Si}-w y_{Sj})/(1-w)$ and
  $y_{Sjl'}=(y_{Sj}-z y_{Sl'})/(1-z)$.
  Substituting these shows that equality of the two proposed
  values for $y_T$ is equivalent to
  $y_{Si}-wz y_{Sl'}+(wz-1)y_{Sil'}=0$.
  Hence one of these three smaller rows must fail. This
  includes $wz=1$ without dividing by $1-wz$.

Each deletion reduces $s(T)$ by at least one since it removes a
vertex having a neighbour, so the component count cannot decrease.
After $j$ deletions the tested length is at most $2^j$.
Reaching a resonance requires at least $a$ deletions because
$m>2^{a-1}$. Reaching a length beyond the cutoff requires
at least $a+1$. In the first case if the final length is still
within $D$, at least one connection remains, and a resonant
row on two sites is zero since $\zeta^m=1$. Thus at least
three sites remain. In the second case at least two sites
remain. This proves both claims of (4) since $p=a+1$.
The descent must terminate, because on two sites a tested
nonresonant short row is the chosen one.

## Counting and projection

For size $l$ there are at most $C^l L^{l-p}$ possible nonzero
nearest rows. Indeed specify a start per component and its
sites in circular order with steps at most $D$. If all gaps
are short choose any one start. Compositions of $l$, short
steps and the distinguished bond cost at most $C^l$.
The remaining choices cost $L^{b(T)}$ and (4) applies.
By (3) the total energy is at most
$$
 \sum_{l\ge p+2} C^l L^{l-p} r^{2l-2} L^{-3}
              \le C' r^{2p+2}/L
$$
when $L r^2$ is sufficiently small. Project onto the translation
character of the singles. This preserves at least unit norm,
does not increase energy, and excludes the two uniform ground
vectors. There are $g-1$ distinct nontrivial characters, with
orthogonal energies by translation symmetry. This proves (1).

## Reproduction

Run `python3 seams.py` here with NumPy (a few seconds).
The [test](seams.py) constructs the cut average on nonrepaired
sets, enforces the deletion recursion and checks (4) for the
resulting rows. It includes all occupations at $m=4$ and
$L=10,14$, a separated-component check at $L=26$, and the
two nonconstant classes for $m=6,L=21$. The largest predicted
zero was below $7.2\,10^{-15}$. The two shortest rings use
the circular algorithm directly below the sufficient proof
cutoff. [Output](seams.txt). Codex (GPT-6), 2026-12-19.
Analytic argument with numerical self-checks, no independent review.
