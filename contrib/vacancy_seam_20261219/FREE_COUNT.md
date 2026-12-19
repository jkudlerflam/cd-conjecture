# Perfect material order on a relatively dense set of physical rings

**[Proved.]** Allow the occupied count to minimize as well.
Take any of the following literal vacancy lifts with their
stated fixed material parameters.

| Physical dimension | Model | Material period $b$ |
| --- | --- | --- |
| 4 | [Qutrit material with vacancies](FOUR.md) | 1379 |
| 10 | [Unbiased or biased markerless material](TEN.md), each under its own hypotheses | $n+1$ |
| 24 | [The 23-letter material with vacancies](D24.md) | 24 |

Put $s=J/t>0$ sufficiently small and fixed, and include
$-\mu N$ with $|\mu|/t=o(\sqrt{s})$ as $s\to0$.
Zero occupied chemical potential is included. For each
member there exists $c>0$ independent of $L,s$ such that
for all sufficiently large $L$ the following hold on
the physical ring.

1. Every sector within $cJ$ of the absolute minimum has
   at most $b-1$ wrong cells, of bounded total length.
   All cells here refer to the cyclic order of occupied
   letters. In dimension 24 there are no mismatches.
2. Among **every** $b$ circumferences
   $L,L+2,\ldots,L+2(b-1)$ there is at least one
   whose whole $cJ$ low window has only perfect cells.
   In particular every contributing count there is
   divisible by $b$. No tuning of $\mu$ to the ring is
   required. The chosen circumferences may depend on
   the fixed couplings.

The first statement forces perfect cells almost surely
in the material translation average in the thermodynamic
limit, since a fixed material interval sees any defect
with probability $O(1/N)$. The second gives a finite
sector gap on a common family of sizes even in the
unrestricted problem. Neither statement asserts perfect
finite-size selection at **every** circumference.

## Locating the minimizing counts

Use hopping units, $u=\mu/t$. For any fixed material
bond let $v$ be its full-contact thermodynamic ground
energy per site. Its finite-ring energy is $Nv+O(1)$
by joining open intervals with one bounded bond and
then closing, as in the
[open energy lemma](../counterexample_campaign/route_a/README.md#3-a-boundary-energy-lemma).
In the following calculation $v$ need not equal any
isolated-cell density.

First, an interaction norm bound and the free sum put
all counts within $O(s)$ energy of the unrestricted
minimum at density tending to $1/2$. Indeed the free
density $f(\rho)=-(2/\pi)\sin(\pi\rho)$ has its unique
minimum there and $u\to0$. At any such count, minimizing
over the full material space, the energy per physical
site is
$$
      f(\rho)-u\rho+s\rho\alpha_\rho v+o(s)+O(1/L),\qquad
        \alpha_\rho=\rho-\frac{\sin^2(\pi\rho)}{\pi^2\rho}.
$$
For the lower bound apply the [fixed-count contact
estimate](../tagged_vacancy_20261218/README.md) to each
matrix in the minimizing state. For the upper bound
tensor a free charge ground state with a full-contact
material ground state and use the same contact limit.
The cover and physical answers agree to $O(1/L)$
in total energy by the [cyclic estimate](../tagged_vacancy_20261218/INTERVAL.md).
Comparing to the nearest half-filled count yields
$$
 c_1|\rho-1/2|^2\le |u|\,|\rho-1/2|+o(s)+O(1/L)
$$
by continuity of $\rho\alpha_\rho$ and strict quadratic
growth of $f$. Thus all these counts have limiting
density within some $w(s)=o(\sqrt s)$ of half, as
required in [(34)](ARRAY.md). Near-minimal sectors at
any such count are also near its fixed-count minimum.

## Bounded remainder

In dimension 10 this is the incompatible-count part
of [the sector proof](TEN.md). For dimension 4 use
the same prefix-sum test and the [length-weighted
comparison](FOUR.md) on any subcollection summing to
zero modulo $b$. To bound the remaining total length
replace it, if at least $b$, by correct cells and
at most one cell of length $b+r$ with $0\le r<b$.
The extra static cost of the last cell is bounded
at this fixed member. Absorb the error proportional
to total wrong length as in (42). A wall-free word
is excluded by the same extensive comparison with
this reference layout. In dimension 24 the local
mismatch and long-interval repairs of [D24](D24.md)
at fixed count follow by the fixed-count contact
estimate on a sector minimum. The separated repairs
there follow from (34) at $q=0$, pairing all unchanged
bonds outside the finitely many joins. Thus the same
nearest-remainder rule holds. For each model take $c$
small enough that these exclusions hold also with
$2c$ in place of $c$ on the cover.

## A finite minimization over circumferences

Let $e$ denote the **isolated** selected-cell energy
per material site. Let $G_X$ be the absolute cover
minimum at circumference $X$ including $-uN$. Minimize
the following quantity over just the $b$ circumferences
in the statement:
$$
          G_X-X\left(-2/\pi-u/2+s\alpha e/2\right).             \tag{43}
$$
Fix a minimizing $X$. Suppose the cover has a sector
within $2cs$ there with a wrong cell of length $l$.
Take its own minimizing vector. There is a unique
$Y$ in the same list such that $q=(Y-X)/2$ makes
$l+q$ divisible by $b$. In particular $|q|<b$ and
$l+q\ge0$. Replace the cell by $(l+q)/b$ correct
isolated ground cells, or erase it if the numerator
vanishes. Store its old state in a passive register.
All edit sizes are bounded by the first assertion.

Apply (34) between the two material sectors. The
unchanged interiors pair in order. At full contact
the retained-cell terms, including any boundary
switches, have identical sums. At most two old ports
and two new joins have to be charged. The new mutual
ports have zero expectation on the inserted product.
Thus the expected full-contact increment is at most
$q e-D_l+4B$, where $D_l$ is the isolated excess of
this wrong cell, and $B=0$ in dimension 4. This uses
the cell's own excess in the dead case too. If a cell
is erased the new direct join is included. Hence
$$
 G_Y-G_X
   \le 2cs-4q/\pi-uq+s\alpha(qe-D_l+4B)+o(s).
$$
Each model has a positive lower bound on $D_l-4B$
at the fixed member. Choose $2c$ smaller than
$\alpha$ times that bound. The inequality contradicts
the choice (43), uniformly for sufficiently small
$s$ and sufficiently large volumes. Finally pass
from $2cs$ on the cover to $cs$ on the physical
ring by the cyclic estimate. This proves the claim
in either parity class without differentiating a
finite-volume energy.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
