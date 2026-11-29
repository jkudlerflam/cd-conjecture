# Physical matching and finite-coupling diagnostics

2026-11-28. Researcher `/root/matching`, requested/selected model
`gpt-6-astra`, reasoning `max`. **[Proved elementary finite-order bound;
numerical local matching; independently agent-checked; no CFT theorem.]**

The modified nine-state model generates interactions comparable to its
slow physical band scale before the extra powers of conversion coupling
are included. The relevant comparison uses Euclidean-normalized physical
Bloch eigenvectors. This contribution supplies two reusable parameter
records, a finite-order coupling budget, and an actual filled-sea
self-energy calculation. It does not establish an exact low-energy
integration or a thermodynamic conformal limit.

## Results

1. [Numerical] At `q=.21,w=.4,D=8,td=.001/8^2,epsilon=1e-8,n=2`,
   the leading symbol has four simple roots, smallest normalized speed
   `1.2860672176e-8`, and strict pair-sum margin `0.0012867512653`.
   The complete conversion expansion through `g16` retains four roots
   at `g=1e-4`; their strict pair-sum margin is `0.0012867498168`.
   At `g=.13`, its empty-vacuum extracted quadratic reference does
   **not** have four unit-circle roots. That point is retained only
   as a coefficient/Hartree-Fock diagnostic.
2. [Proved bound, numerical arithmetic] The local conversion remainder
   can be reduced at fixed nonzero `g` by retaining more of the exact
   two-cell conversion series. The bound below is uniform in cell
   count and includes all Fock sectors. Combined with the existing
   fourth-order local normal form, a fully nonzero fixed-
   coefficient finite-order budget is feasible. Its hierarchy is severe.
3. [Numerical, independently checked] Team D's accessible diagnostic
   `q=.5,w=.8,D=1,Delta=.5,g=.1,td=.01,chi=2.5e-9`
   lies outside the old selector hypotheses but has positive actual
   local auxiliary gaps. Its exact finite-`g` second-port-order operator
   has a quartic norm/slow-speed ratio `1.22070`, while the **projected
   forward** relative norm is only `0.0344032`. One-pass filled-sea
   Hartree-Fock shifts individual roots by about `0.05`, but retains
   four simple crossings and an all-distinct quartet margin about
   `0.100645`. Large individual shifts do not establish a resonance.

## A reusable conversion remainder

On one selected-cell bond, write the second-port-order coefficient as

\[
K_2(g)=-PV(R_0^{-1}+gC)^{-1}VP
       =\sum_{j\ge0}g^{2j}K_{2,2j}.
\]

Odd terms vanish by charge conservation. Suppose the unconverted charged
pair has gap `G0>0`, `||C||<=2`, and the port source satisfies
`||VP||^2=2 zeta`. For `2|g|<G0`, the Neumann series gives

\[
\left\|K_2(g)-\sum_{j=0}^{r}g^{2j}K_{2,2j}\right\|
\le {2\zeta\over G_0}
 { (2|g|/G_0)^{2r+2}\over1-(2g/G_0)^2}.
\tag{1}
\]

This is a full two-cell operator norm, not a one-particle norm. Each
returning second-order port word uses one bond. Thus the corresponding
interaction norm on any open chain or bulk ring is bounded by two
times `exp(2 kappa)` times (1), independently of the number of cells.
Removing a scalar costs at most another factor two. The usual small-ring
wrapping qualification remains: use the bulk oriented-bond decomposition
or retain winding terms explicitly.

For the proof-compatible model `G0=4`, and with
`W=lambda^2 g^2 zeta D^(-2n-2)`, the **one-bond** remainder divided by `W`
after multiplying by `lambda^2` is

\[
{D^{2n+2}g^{2r}\over2\,4^{r+1}(1-g^2/4)}.
\tag{2}
\]

This recovers the earlier `g4` and `g6` bounds and lets one retain computed
higher connected Fock operators rather than declaring them absent. The
finite coefficient list alone is numerical; (1)-(2) bound its analytic
truncation error, not floating-point error. The parameter `r` is fixed
before taking the thermodynamic limit. No uniform-in-`n` or infinite-order
Schrieffer-Wolff convergence is claimed.

## Physical velocity and field conventions

For the normalized physical symbol

\[
\widehat h(k)=Te^{ik}+T^\dagger e^{-ik}+M+F,
\qquad \|u_a\|_2=1,
\]

the signed speed is

\[
\widehat v_a=u_a^\dagger
  (iTe^{ik_a}-iT^\dagger e^{-ik_a})u_a.
\tag{3}
\]

`matching.py` balances the root polynomial by a single scalar, refines
each root by the determinant, and evaluates (3) in the physical flavour
metric. It never uses eigenvalues of a whitening congruence as speeds.
Finite differences agree with (3) within `1.7e-10` relative at the common
point; root energies are below `3.1e-23` in normalized units. Channels
independently rebuilt the literal `K22` hopping and on-cell blocks,
agreeing within `7.96e-16` and `9.33e-11` relative respectively. The
on-cell error includes subtractive cancellation of a larger scalar.

For a bond quadratic `h` on the orbitals of cells 0 and 1, the bulk
symbol is `h_LL+h_RR+h_LR exp(ik)+h_RL exp(-ik)`.
The actual one-cell field `chi diag(gamma)` must then be added **once**.
Extracting a two-cell operator with both cell fields and summing both
diagonal blocks would double this field. An early transient diagnostic
made this mistake; it was corrected before the saved deliverable. Every
saved finite-`g` record extracts `K2` with `field_scale=0` and adds the
one-cell field once. The auditor independently checked both identities.

The two-cell quartic convention is

\[
\sum_{i<j,k<l}U_{ij,kl}c_i^\dagger c_j^\dagger c_lc_k.
\]

The chiral projection uses actual cell Bloch phases as well as physical
flavour vectors, with no extra `1/4` in the restricted-pair sum.

## Common proof-compatible diagnostic

`diagnostic.json` gives the four leading momenta

```
-2.596466572896352, -0.4889105386176473,
 0.4895539142503000, 2.595823197263699
```

and their normalized signed speeds

```
-1.4658187611347555e-8, -1.2860742497620546e-8,
 1.2860672176047993e-8,  1.4658278964201924e-8.
```

The ratio of largest to smallest absolute speed is `1.13977549`, despite
the much larger dispersion away from the roots. Its source visibility
is `zeta=.0016258508175330565` and `s0=zeta/8^6`.

The shared numerical target in `common_point.json` now uses
`g=1e-4, lambda=1e-7`, with `hL=lambda^2 g^2 s0 epsilon/q^2` and the
previous exact length-selector `nu_head`. The conservative nonzero-port
sector condition is satisfied because
`lambda < 2.4437922503359493e-7`. Four roots persist in the conversion
quadratic through `g16`; their largest leading-root displacement is
`1.3228049447e-4`. The analytic conversion tail from (2) is below
`5.1e-65` in normalized units. This does not certify the separate
finite-`lambda` quadratic or all-scale interacting theory. The resulting
physical energy scales are unsuitable for ordinary double-precision
full-Hamiltonian eigenvalue subtraction.

`common_couplings.json` also records the failed `g=.13` empty-vacuum
quadratic reference. Its normalized quadratic correction has norm
`2.8758e-6`, much larger than the slow speed. This failure is not proof
that the interacting model loses two modes: on a filled sea, the quartic
Hartree-Fock term cancels much of this empty-vacuum one-body shift. At
leading `g2`, the combined shifts are about
`(+.00525418,+.00220392,-.00223744,-.00522070)`, and the opposite-pair
mismatch changes from `-.00128675` to `-.00121976` at linear order.
No self-consistent or exact interacting conclusion is drawn from this.

The manager caught an initial quadrature failure at this point: splitting
only at Fermi roots did not resolve a narrow avoided-crossing eigenvector
rotation near `+/-pi/2`, and the 128/256 density discrepancy was `3.26e-4`.
The final code adds panels around these points; the discrepancy is now
`1.93e-15`. The shifts above are the corrected values, and the script
rejects quadrature discrepancies larger than `1e-10`.

For comparison with the **complete existing** local remainder theorem,
the same band point admits the numerical schedule

```
g = 2^-50, lambda = 2^-232, hL = 2.3290811892e-185.
```

Using `kappa_CAR=10.7040605278`, the three contributions to `I/W`
(conversion, fourth order, unprojected fifth remainder) are

```
5.1271876320e-17, 6.5752823250e-90, 8.7413658000e-17.
```

Thus `4I/(W vhat_min)=4.313477e-8`, below the diagnostic momentum threshold
`delta4/100=1.286751e-5`. The analytic-radius, block-ground-state and
sector-selection inequalities also hold. The smallest physical-site
speed is about `10^-185.402`. This is an arithmetic finite-order budget,
not an interval band certificate or an interacting CFT certificate.
Every coefficient is fixed as cell count increases.

The new endpoint readout estimate improves the mixed fourth-order bound
from `4.80375e-46` to `1.09868e-47` in this budget. The displayed full
normal-form budget still uses the old larger constant, preserving the
complete known remainder rather than silently replacing it by a partially
improved estimate. Pure port and unprojected residual terms remain.

## Team D accessible point

`d_team_point.json` uses the exact diagnostic specified by Team D:

```
n=2, q=.5, w=.8, D=1, Delta=.5, g=.1, td=.01,
chi=2.5e-9, hL=lambda^2 chi, trial lambda=.1,.05.
```

It retains the matched phases and microscopic dimension nine. This point
does not inherit the all-n parameter schedule or the `q<=1/4,w<=1/2,
Delta=3` sector theorem. Direct small-matrix calculations give clock gap
`.8961510608` and unconverted carrier gap `.4187896511`. Conversion norm
at most `g` then gives a valid one-cell auxiliary gap lower bound
`.3187896511` and charged-pair bound `.6375793021`. The old gap `G=3`
would be false here.

The literal 2448-state two-cell resolvent, before multiplying by
`lambda^2`, gives:

| Quantity | Value |
|---|---:|
| Leading smallest physical cell speed | `4.4115271745e-9` |
| Finite-g vacuum quadratic smallest speed | `4.7371379318e-9` |
| Full quartic Fock-operator norm | `5.7826334803e-9` |
| Higher-than-quartic Fock remainder norm | `1.4536777480e-13` |
| Quartic norm / finite-g slow speed | `1.22070194` |
| Projected quartic forward relative norm | `.03440321054` |

The finite-`g` empty-vacuum quadratic has four roots

```
-2.607978032069766, -0.590864332851846,
 0.644167095691696,  2.553703304936752.
```

They differ by up to `.0733710` from the leading roots. The literal
quartic is therefore retained when assessing the physical reference;
using only the original bare momenta is not a controlled matching step.

For the first-order filled-sea calculation, let
`D_pq=<c_p^dagger c_q>` on the two-cell orbital basis. Each term
`U_ij,kl c_i^dagger c_j^dagger c_l c_k` contributes

```
Sigma_ik += U_ij,kl D_jl
Sigma_jl += U_ij,kl D_ik
Sigma_il -= U_ij,kl D_jk
Sigma_jk -= U_ij,kl D_il.
```

`vertices.py` obtains `D` by quadrature split at all four finite-`g`
roots and the additional avoided-crossing panels described above.
Orders 128 and 256 agree within `1.27e-15` in operator norm.
One Hartree-Fock pass yields four simple roots

```
-2.554756791631589, -0.536498065612146,
 0.589826917806002,  2.501458766445242
```

with minimum speed `4.7585335381e-9`. The signed `(0,3)-(1,2)` mismatch
changes from `-.10757748997` to `-.10662687738`; the three all-distinct
marginal quartet mismatches stay nonzero. The smallest strict pair-sum
margin changes from `.00594996840` to `.00598211170`. These strict minima
involve repeated branches and are stronger requirements than the actual
derivative-free marginal-quartic nonresonance condition. Channels records
the exact quartet projection and this distinction separately.

The large individual displacement fails a conservative displacement
budget, but **does not demonstrate a resonance or instability**. Conversely,
one successful Hartree-Fock pass is not an all-scale proof: it omits
higher self-energy/vertex corrections, the small generated higher-body
operators, and finite-port connected clusters beyond those computed.

The one-edge fourth-port-order non-scalar norm is `1.3116724780e-7`.
Relative to the `lambda^2` slow scale, it contributes a norm ratio
about `.277` at `lambda=.1` and `.0692` at `lambda=.05`. Its quartic
part is smaller, but connected three-cell fourth-order terms and small
periodic winding terms must still be retained. The literal finite-size
comparison should therefore test the fourth-order size dependence rather
than treating the accessible point as already controlled by the old
small-coupling theorem.

## Audit and reproduction

The channels agent independently rebuilt the literal `K22`/`K24`
coefficients at the common point and rebuilt the full finite-`g` Team D
tensor, reproducing the latter forward norm exactly at reported precision.
The dedicated auditor reconstructed a 16-state Gaussian density matrix
from the Team D correlation data and computed
`Sigma_ij=Tr rho { [c_i,H4], c_j^dagger }` directly with CAR matrices.
It agrees with the contraction above within `1.92e-24`; the quartic
Wick energy agrees within `1.24e-24`. The auditor also verified the field
counting. This is independent AI agent checking, not human review.

From the repository root, using a Python environment with NumPy/SciPy:

```sh
python contrib/unbounded_d9_ir_20261128/matching/matching.py
python contrib/unbounded_d9_ir_20261128/matching/common_couplings.py
python contrib/unbounded_d9_ir_20261128/matching/d_team_point.py
```

`common_couplings.py` consumes the channels agent's saved conversion
coefficients through degree 16. The local environment used was
`/tmp/quartet-20261125-venv/bin/python`. Each script takes under a second;
no many-cell or sustained many-body computation was run on the Mac.
The actual source hashes for the leading symbol are in `diagnostic.json`.

The next decisive calculation is Team D's fixed-coefficient finite-size
comparison retaining the actual quartet and finite-port connected terms,
with enough precision to resolve the predicted slow levels. On the proof
side, the missing result is still an exact low-energy/RG theorem controlling
dressed momenta and the unprojected auxiliary residual at arbitrarily long
distances. A local norm bound uniform in volume is necessary but does not
by itself supply that theorem.

## Follow-up: the complete three-cell fourth coefficient

The subsequent [three-cell comparison](THREE_CELL.md) uses Team D's
polished IAS job17797422 and the exact connected fourth-order formula
derived with the channels agent. At lambda=.1, including the complete
K4 reduces the vacuum-centered full64-state error from `1.9078e-11` to
`5.9252e-14`; at `.05`, from `1.1896e-12` to `1.0258e-15`.
These residuals are below the declared numerical comparison floor,
so they do not establish a resolved sixth-order coefficient or a CFT.
The first unpolished M3 run is explicitly rejected by the postprocessor.
The same follow-up resolves the forward-eta discrepancy: `.03666753`
uses leading bands, while `.03440321` uses finite-g vacuum-quadratic
bands for the same physical quartic tensor.
