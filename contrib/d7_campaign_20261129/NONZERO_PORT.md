# Ground-sector selection with a nonzero port on seven states

November 29, 2026. **[Proof for each fixed cell length on compatible
finite rings.]** The original seven-state Hamiltonian can retain its
selected cell pattern at nonzero conversion and port amplitudes with
the illegal-pair penalty set to zero. This applies to independent complex
LL and RR swaps. It also removes one microscopic coupling and its four
diagonal two-site matrix units in the original projector representation.
The conclusion concerns selection among cell patterns. The interacting
spectrum **inside** the selected sector remains a separate problem.

## Hypotheses and bound

Use the literal seven-state bond with alphabet `L0,L1,R0,R1,W,A,B`,
unit head-walk magnitude, the signed A walk, conversion
`A R1 ↔ B R0` of strength $g$, and antisymmetric port
`WW ↔ BA−AB` of strength $\lambda$. Active heads cost
$\Delta>|g|$ above W. Write $u_L,u_R,t_L,t_R$ for the two data fields
and two complex swap amplitudes **in physical energy units**, including
their common weak scale. Define

    epsilon = max(|u_L|,|u_R|) + max(|t_L|,|t_R|),
    B = sqrt(2) |lambda|.

Let $b=n+1\ge2$ be the target physical cell length. In the walk energy
unit choose the per-head chemical potential and constants

    a_l = 2 [1 − cos(pi/(l+1))],     D_l = (l+1)a_l − l a_(l+1),
    nu = 2 − (D_(b−1)+D_b)/2,       e_* = (nu−2+a_b)/b,
    sigma = (a_(b−1)−2a_b+a_(b+1))/2,    gamma = sigma/(b+1).

For $K\ge0$, including $K=0$, a sufficient condition is

    epsilon < gamma,     margin = sigma (1−epsilon/gamma) − 2B > 0.       (1)

On any periodic ring with length $L=M b$, the full ground space is
supported on the translated tilings of live length-$b$ cells. If a
competing pattern has $r\ge1$ wrong cells (wrong live length or headless),
its exact bottom energy exceeds the selected-sector bottom by at least
$r\,\mathrm{margin}$. Every all-L or all-R sector also lies strictly
above the selected energy. Active heads are retained in each selected
cell at nonzero port. The comparison minimizes over total charge.

## Isolated cells

For $\ell\ge1$, the bare W-cell minimum is $\nu-2+a_\ell$.
The prefix-parity gauge makes the isolated A and B walks copies of the W
walk. It preserves both swaps and both fields. Conversion has norm at most
$|g|$, since its edges form a matching. Thus the bottom of the isolated
live cell, including all backgrounds, is attained in the W sector.
The backgrounds can lower it by at most $\ell\epsilon$. Each field has
norm at most the first maximum in $\epsilon$, and an internal bond has
swap norm at most the second. The zero-bit W ground clock attains the
bare energy as a trial vector even with the backgrounds present.
[Seven-state zero-port proof](../unbounded_smaller_d_20261128/SELECTION.md)

The function $a(x)=2[1-\cos(\pi/(x+1))]$ is strictly convex for
$x\ge1$. For the bare excess
$F(\ell)=\nu-2+a_\ell-\ell e_*$, direct substitution gives
$F(b)=0$ and $F(b-1)=F(b+1)=\sigma>0$. Convexity yields
$F(\ell)\ge\sigma$ at every wrong length. For the density,

    (nu−2+a_(l+1))/(l+1) − (nu−2+a_l)/l
        = [2−nu−D_l]/[l(l+1)].

Since $D_{\ell-1}-D_\ell=\ell(a_{\ell-1}-2a_\ell+a_{\ell+1})>0$
for $\ell\ge2$, the smallest competing density gap occurs at $b+1$
and equals $\gamma$. Thus $F(\ell)\ge\ell\gamma$ at every wrong
length. A headless cell also obeys both bounds on its bare excess
$-\ell e_*$, because $-e_*=a_b-a_{b+1}+\sigma>\sigma$, and
its illegal-pair energy is nonnegative. Consequently each wrong cell
costs at least

    bare excess − l epsilon >= sigma (1−epsilon/gamma)                 (2)

relative to $\ell e_*$. For large $b$, $\sigma\sim3\pi^2/b^4$ and
$\gamma\sim3\pi^2/b^5$. Both are strictly positive for each member.

## Compare with a selected trial state on the same ring

The conserved two-site boundary is
`B_i = [letter_i is not L][letter_(i+1) is not R]`. Its intervals are
live `L* H R*` or headless `L+ R+`. Between successive boundaries,
head walks, conversion, fields and both LL/RR swaps act inside the cell.
Only a port can act across a boundary and its full norm is $B$.
If desired, fixing the LR pattern resolves the headless factors further.
The only words without a boundary consist entirely of L or entirely of
R. These statements follow directly from the physical transitions.
[Literal rules and conservation checks](../unbounded_smaller_d_20261128/independent_audit/README.md)

Cut every port incident on a wrong cell. At most $2r$ such terms are
removed. Let $G_j$ be the exact open-chain ground energy of each remaining
run of selected cells, keeping its internal ports and all head states.
If $s$ is the total length in wrong cells, the competitor is bounded below
by $\sum_j G_j+s e_*+r[\sigma(1-\epsilon/\gamma)-2B]$ by (2).

On a compatible ring, $s/b$ is a positive integer. Build a variational
state in one translated fully selected sector by concatenating the same
open runs with $s/b$ fresh selected cells. Use a ground vector on each
run with definite parity of the total number of active heads. This
parity is conserved because a port creates or removes two active heads.
In each fresh cell use the zero-bit W clock. Every new port connecting
two factors flips their parities individually, and therefore has zero
expectation in this product. With only one fresh cell and no runs the
single-cell ring port is identically zero, since that cell contains one
head. The selected energy is at most $\sum_j G_j+s e_*$.
This proves (1) without an extensive remainder or a gap assumption on
the selected runs. Finally, on a ring with no boundaries the energy is
at least $-L\epsilon>L e_*$, while the selected W product has energy
$L e_*$. This covers the full Hilbert space.

The seven-state comparison uses the cut idea from the
[earlier frozen-chain argument](../markerless_uniform_matching_20261118/DEFECTS.md),
with a new check of the background terms, explicit wrong-length costs,
and a same-length variational replacement. The required hypotheses
include the stated clock, the data-independent walks up to gauge, and
the two head-independent swaps. Changed clocks, fields on the heads,
mobile vacancies or imposed charge sectors need their own checks.

## Simple choices for the head chemical potential

The midpoint formula makes the left and right wrong-cell costs equal.
The same proof works at **every** $2-D_{b-1}<\nu<2-D_b$.
With $F$ and $e_*$ evaluated at that $\nu$, take

    sigma = min(F(b−1), F(b+1), −e_*),
    gamma = min(F(b−1)/(b−1), F(b+1)/(b+1), −e_*).

Both constants are positive. Convexity gives the first lower bound
for every wrong live cell, monotonicity of the densities gives the
second, and the inclusion of $-e_*$ covers every headless interval.
All other steps of the comparison are identical. For example, the
stored-clock sectors $n=2,3,4,5$ admit the simple choices
$\nu=1/2,1,5/4,3/2$ respectively. Their $(\sigma,\gamma)$ values are
approximately $(.100917,.025229)$, $(.040492,.008098)$,
$(.017607,.004402)$ and $(.004502,.000643)$. In particular the first
two apply to the zero-penalty simplified seeds at their actual head
chemical potentials. The physical port and background strengths must
still satisfy (1).

## Adding one diagonal head readout

In the five-flavour variant, add $h\sum_i |W R1\rangle\langle W R1|_{i,i+1}$
in physical units. This is one diagonal matrix unit on each bond. It is
intracell, preserves the open-run active parity, and annihilates the
zero-bit W trial. In a fixed one-head cell its norm is at most $|h|$
regardless of its length, since only the bond immediately to the right
of that one W head can contribute. No headless cell or all-L/all-R ring
supports this term. Keep it in each selected open run before the
variational replacement. The isolated wrong live cell lower bound (2)
can decrease by at most $\max(0,-h)$, by the operator inequality for
the signed projector. Thus the same global selection conclusion holds
under the explicit sufficient condition

    epsilon < gamma,    sigma (1−epsilon/gamma) − 2B > max(0,−h).

This derivation uses the original charged-sector bound before adding
the readout. It does not require the W and active isolated-cell
Hamiltonians to remain gauge copies after the readout is added.
Projection of the new term on the neutral clock gives the diagonal
logical operator $h\sum_{j=0}^{n-1}|v_j|^2 f_j^\dagger f_j$.
This follows for every occupation word from the probability that the
head lies immediately before bit $j$. The extra physical coupling
therefore has a specified profile, with no independent choice of the $n$
diagonal entries.

## Finite-ring check and provenance

The coordinator derived this comparison and tested three small compatible
rings with real data fields, independent complex swaps, nonzero conversion
and port, and zero illegal-pair penalty. The test imports the archived
literal physical bond, builds the full ring over all seven states per site,
and diagonalizes every connected component of the physical transitions.
It checks every component against the predicted cost for its number of
wrong cells. These diagnostic coefficients exercise the sector argument.

| Physical sites | Target cell length | Physical states | Lowest competing energy minus selected energy |
|---:|---:|---:|---:|
| 4 | 2 | 2,401 | 0.58132064 |
| 4 | 4 | 2,401 | 0.60110055 |
| 6 | 3 | 117,649 | 0.21068732 |

Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 contrib/d7_campaign_20261129/check_selector.py`
with NumPy and SciPy. The [full output](selector_checks.json) includes
the margins and every wrong-cell-count minimum. The proof and numerical
assembly were prepared by the GPT-6.2 Astra coordinator. The microscopic
team's [independent proof review](../d7_microscopic_checks_20261129/auditor/PROOF_REVIEW.md)
checks the midpoint comparison, including complex swaps, headless sectors,
active-head parity and the smallest rings. The simplification team
independently evaluated the [interior-plateau bounds and finite parameter
examples](../d7_simple_coefficients_20261129/physical/README.md).
