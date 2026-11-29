# Literal finite-coupling d=9 diagnostics

2026-11-28. Author: team-D literal researcher, OpenAI GPT-6 Astra,
reasoning max. The team's auditor independently reconstructed the literal
bond and reproduced the first finite-coupling spectra and K2/K4 operators;
no independent human review is implied. [RESULTS.md](RESULTS.md) records
completed IAS jobs 17797333 and 17797422, their numerical controls, the
two-cell winding artifact and the accepted three-cell full-Fock bridge.
[M3_DESIGN.md](M3_DESIGN.md) records the follow-up design, the required
eigenspace polishing and the completed outcome.

## Exact object

`finite_cluster.py` applies the literal modified nine-state bond in
`markerless_all_n_20261118/model.py`. The physical alphabet remains
`L0,L1,R0,R1,W,A,B,XA,XB`; there are no marker, vacancy or encoded physical
states. All interactions are the same Hermitian nearest-neighbour bond,
plus the indicated one-site diagonal terms. These can equivalently be
split equally between adjacent bonds. The microscopic Hamiltonian is
one-site translation invariant before restricting an exact frozen sector.

The fixed boundary-projector pattern has cells of `n+1` physical sites.
Each cell retains every `5(n+1)2^n` allowed head/clock/payload word. The
calculation restricts only the exactly conserved even number of charged
(non-W) heads, then diagonalizes exact total-charge blocks. In the code,
physical charge is twice logical particle number: data `1` has charge 2,
A/XA charge -1, B/XB charge +1. Charge conservation is verified against
every nonzero matrix entry. Every physical transition is applied before
restriction, and any outgoing transition raises an error.

For n=2, two cells have 2,448 even-parity physical states and 16 logical
Fock states. Three cells have 84,672 physical states and 64 code states;
the largest charge block has 23,220 states. These are sector dimensions,
not microscopic on-site dimensions.

The vacuum-clock code is the product of normalized lowest eigenvectors of
`-q` hopping with the `-1` left-end bias, tensored with every payload bit
word. Its physical Gram matrix and zero-port residual are measured. The
code is used to compare a low spectral subspace, never to replace the
literal Hamiltonian being diagonalized.

## Periodic versus padded-open calculation

`two_cell.json` is the existing well-conditioned coefficient diagnostic:
q=.21, w=.4, D=2, Delta=3, g=.13, td=.08, chi=.2 and lambda=.12,.06,.03,
with hL=lambda² chi. The open cluster includes two fixed data pads. This
point does **not** have the desired two-band low-energy symbol; the large
field makes it useful for the complete finite-lambda coefficient and clock
readout comparison only.

`ring_two_cell.json` is a different, explicitly uncertified diagnostic:
q=.5, w=.8, D=1, Delta=.5, g=.1, td=.01, chi=2.5e-9 and lambda=.1,.05.
It applies the literal bond to all six cyclic physical edges, including
the wrapping edge, without pads. The solver worker selected the point to
increase resolvable mode scales. It violates the known sector-selection
hypotheses q<=1/4, w<=1/2 and Delta=3. No global ground-sector or CFT
conclusion is inherited from the certified small-coupling schedule.

For two periodic cells the two oriented ports act on the same two cells.
Consequently cross-source terms can survive in second-order elimination.
The script computes K2 and K4 with the **sum of the two literal ports**,
and separately reports the difference from adding the individual-port K2
operators. It never replaces this ring with two copies of the open-cell
coefficient.

Full-Fock normal ordering uses the displayed linear bit order. On a ring,
the wrapping physical tensor interaction includes the corresponding
Jordan-Wigner parity twist. A higher-degree full-Fock boundary term is not
by itself evidence for a generated bulk many-body interaction. Complete
matrices and charge-resolved spectra are retained to permit the correct
comparison.

## Matching and precision controls

Let P be the orthonormal physical code, H0 the full zero-port literal
Hamiltonian after subtracting the vacuum-clock constant, V the full port
operator and F the count of physical L1 letters. The script computes the
canonical coefficient matrices of H0+lambda V+lambda² chi F through
fourth order, with the full reduced resolvent
`R=(H0+PP*)^(-1)-PP*`. No Gaussian or one-particle approximation is used.
The finite-g conversion interaction is retained exactly inside H0.

Each exact charge-block low band is mapped into the physical code using
the positive-overlap polar frame. The code overlap, orthogonality,
eigenpair residuals, auxiliary separation, complete low spectrum and
full-Fock matrices are saved. The errors against lambda²K2 and
lambda²K2+lambda⁴K4 are reported both including and after removing the
vacuum scalar, along with their lambda^6 ratios. Double precision is
explicitly declared; residual-to-mode-spacing ratios diagnose unresolved
scales rather than treating tiny floating-point differences as modes.

The selector diagnostic prints the actual inequality
`E_(n+1)-5 sqrt(2)|lambda|`, the required head chemical potential and each
parameter hypothesis. The chemical potential is a constant in this
fixed-head sector, but it remains necessary for a full microscopic
sector-selection statement.

## Reproduction and dependencies

The manager submits IAS jobs through `tools/typhon/typhon.py`. Required
source snapshots are:

- `contrib/unbounded_d9_numerics_20261128/literal/finite_cluster.py`;
- the actual JSON configuration being run;
- `contrib/markerless_all_n_20261118/model.py`;
- `contrib/markerless_uniform_matching_20261118/cluster.py`.

Example command inside the IAS snapshot:

```sh
python contrib/unbounded_d9_numerics_20261128/literal/finite_cluster.py \
  --config contrib/unbounded_d9_numerics_20261128/literal/ring_two_cell.json \
  --output ../results/ring_two_cell.json
```

Only compilation and non-numerical source checks are performed on the Mac.
The manager owns cluster submissions, fetching and Git synchronization.
