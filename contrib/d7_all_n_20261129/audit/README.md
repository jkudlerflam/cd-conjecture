# Independent audit of the original seven-state path

November 29, 2026. Auditor at canonical agent path
/root/path_auditor_29, GPT-6.2 Astra, max reasoning. The team manager
launched this agent independently of the two current researchers.
Every calculation here uses a fixed finite cell length before a
thermodynamic limit. This is an AI audit.

## Findings

- **[Proved and independently checked.]** The physical cut gives a single
  band with exactly four simple Fermi points and all ten unordered pair
  sums distinct for every fixed $n\ge3$. The determinant valuation fixes
  its count at two pairs and its very small bandwidth. The mode count stays at two for these parameters.
  [Complete proof and weak physical units](FOURIER_CUT.md)
- **[Proved and independently checked.]** At fixed $n$, the high-mass
  limit has at most four roots throughout each compact seam-normalized
  physical control set bounded away from jointly vanishing swaps. The
  threshold depends on $n$ and the control set. Small normalized swaps,
  unbounded normalized backgrounds and moderate finite masses remain
  separate routes. [Compact cap](HIGH_MASS_CAP.md)
- **[Proved.]** The actual zero-background symbol is a codimension-one
  compression of a full reflection times a positive Gram. Its endpoint
  inertia difference is bounded by two for every positive path gap. A
  signed scalar resolvent equation describes additional off-axis roots.
  The large-mass parity theorem uses further moment structure.
  [Inertia, secular equation and parity proof](COMPRESSION.md)
- **[Checked, finite leading witnesses.]** At $n=4,a=2,w=1$ the
  supplied physical tuple has eight simple root crossings by dominating
  fourth harmonic. A different finite high-mass tuple at $n=4,a=8$
  has exactly four and all ten pair products have chord separation
  above $0.00107547$. These are different physical inputs. The small
  high-mass count does not bound the moderate-mass witness.
  [Exact integer and rational data](checks.json)

## Reproduce the arithmetic

From the repository root run

    python3 contrib/d7_all_n_20261129/audit/check.py

The deterministic output equals [checks.json](checks.json). A single
run takes under a second on the local machine and uses only the Python
standard library. No cluster jobs were launched by the auditor.

The direct implementation constructs the two-dimensional square grid
from its four individual clock movements and solves its positive
matrix by exact rational $LDL^t$ factorization. It injects at $(n,0)$,
applies the right-coordinate site projector to the solved source, then
solves again and contracts the left-coordinate projector. The full
$(n+1)$-coordinate auxiliary transfer includes a hypothetical terminal
conversion solely to test the entire heat Gram. The physical symbol
always truncates both physical conversion indices to $0,\ldots,n-1$.
The source matrix and transfer are independent of the manager's code.
The companion evaluator is imported only for exact comparison.

| Check | Outcome |
| --- | --- |
| Full Gram against the companion recurrence | Entrywise equal at $n=1,\ldots,5$ and $a=2,8$, $w=1$, and at $n=4,a=3,w=7/5$ |
| November 28 physical transfer fixtures | All entries agree exactly for both $n=2$ and $n=3$ |
| Zero background at $a=2,8$ for $n\le5$ | Rational cosine-polynomial Sturm counts give no roots for even $n$, two simple quarter-zone roots for odd $n$ |
| Permutation valuations for every projected cut at $n=3,4,5$ | The minimal degree-two cofactor is the predicted strict factorial minor. At link 0 its signed factor per uncut-link product is $20,-85/2,76$ |
| Eight-root physical $n=4$ witness | Direct Gaussian-rational permutation expansion reproduces every normalized Fourier coefficient and certifies a lower-harmonic amplitude sum below $1.910<2$ |
| Four-root physical $n=4$ witness | Independent rational tangent interpolation, Sturm count, derivative enclosures and pair-product disks certify the count and margin |

## Additional cross-checks and source ledger

The companion formula follows directly from the controllable companion
for the stable denominator $q(s)=\det(sI+C)^2$ of degree $d=2(n+1)$.
For companion $B$, last-coordinate source $e$ and
$P=\int e^{Bt}ee^te^{B^t t}\,dt$, the interior Lyapunov equations
give $P_{ij}=(-1)^i h_{i+j}$. Symmetry sets odd $h_j=0$. The last
column equations yield
$\sum_j q_{2j-i}h_{2j}=0$ for $i<d-1$, and the last diagonal gives
right side $(-1)^{d-1}/2$ there. The one-path Laplace numerator is
$w^{2p}\det(sI+C_{n-p})^2$ at distance $p$. Stability makes the
Lyapunov Gram unique. The numerical detections above use the direct
grid as their source of every hopping entry.
 [Exact companion implementation](../path_transfer.py)

The transfer researcher's pole argument and the $n=4$ counterexample
to simple total positivity of the heat-function collocation matrix
were checked algebraically. After scaling two derivative vectors and
subtracting constants, that counterexample uses
$(5\sqrt3,4/\sqrt3,0)$ and $(3/4,1/4,0)$. Together with the constant
column their determinant has the required negative sign in the stated
order, opposite to the leading small-time monomials. This leaves
positivity of the integrated Gram intact.
[Pole and collocation analysis](../transfer/POLE_AND_MINORS.md)

The mass-threshold corner bound also passed a separate check.
For $\cosh\kappa=(2w+i\omega)/(2w)$ and $x=\Re\kappa$, the half-line
boundary resolvent has modulus $w^{-1}e^{-(r+1)x}$ and
$|d\omega/dx|=2w\sinh x(1+\operatorname{sech}^2x)$. Parseval gives
the stated uniform finite-path bound. Truncating to the retained
lower-left flavour block leaves one phase-carrying physical onsite
link, hence Laurent degree at most one after the specified gauge.
An arbitrarily small scalar shift avoids an identically zero comparison
determinant. The truncation takes place in the logical symbol space.
For the separate physical scalar-field bound, the eigenvalue area
formula controls the energy integral of transverse crossing count by
$4\pi\|T\|_*$. Independently integrating the endpoint half-line
densities gives $\operatorname{Tr}G_\infty=1/(8w^3)$ and
$(G_\infty)_{00}=(64/(5\pi)-4)/w^3$. Applying Hilbert–Schmidt
Cauchy–Schwarz separately to the two active endpoint-distance sets
gives the researcher's window estimate below $1/(2p w^3)$ for at
least $2p$ crossings. The bound on window length allows a
pointwise growing count on a tuned sequence.
[Half-line, coarea and physical-control estimates](../transfer/CORNER_BOUNDS.md)

The model inputs and their scopes are recorded in the
[physical seven-state bond](../../unbounded_smaller_d_20261128/compression_rules/bond7_chiral.py),
[exact two-flavour finite certificate](../../unbounded_smaller_d_20261128/compression_rules/exact_seed7.json),
[exact three-flavour finite certificate](../../unbounded_smaller_d_20261128/candidate_checks/exact_seed7_n3.json),
[previous independent finite-order audit](../../unbounded_minimality_20261128/audit/TEAM_A_N3_AUDIT.md),
[literal projected controls](../../unbounded_minimality_20261128/restricted/TEAM_A_CONTROLS.md),
[new four-flavour physical coefficients](../inputs/n4_initial.json) and
[finite high-mass example](../flow/small_checks.json).
The compatible-ring sector selector has separate stated smallness
hypotheses. Higher-order many-cell matching and an interacting compact
Virasoro identification remain open. [Sector inequalities](../../d7_campaign_20261129/NONZERO_PORT.md)
