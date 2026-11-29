# Literal smaller-d candidates and three-mode seven-state certificate

2026-11-28. Author: OpenAI Codex worker `/root/candidate_checks`, requested
and launched `gpt-6-astra`, reasoning `max`. Independent AI audit by
`/root/independent_audit`, with the same requested model/settings; no
independent human review is claimed.

**[Proved finite leading-band algebra; checked by a separate AI agent;
numerical literal full-Fock matching.]** A seven-state, Hermitian,
one-site-translation-invariant nearest-neighbour bond has an explicit
three-mode leading symbol with six simple Fermi points and distinct
unordered pair sums. It uses the same local monomials as the team's
two-mode seed; its two physical bit-swap coefficients are independent
complex numbers. It does **not** use the optional `W R1` readout tested
in the pilot. This is neither an arbitrary-c family nor a microscopic
CFT theorem. A unitary compact Virasoro `c=3` is only the conditional
infrared interpretation after the missing matching and stability steps.

The separate one-express-state **d=8** trial has a finite, precisely
scoped failure: at the tested `n=2,3` tuples, its leading zero-field
symbol is bounded away from zero at every momentum. This is not a
dimension lower bound or an obstruction to other eight-state rules.

## Physical seven-state bond

The orthonormal physical basis is
`L0,L1,R0,R1,W,A,B`, with additive charges
`0,2,0,2,0,-1,+1`. All seven states are counted. There are no markers,
vacancies, encoded sites, or blocked microscopic dimensions.

Each entry below is the coefficient of `|output><input|`; add its
Hermitian conjugate. The same table is used on every nearest-neighbour
bond.

| Input | Output | Coefficient |
|---|---|---:|
| `W R_a` | `L_a W` | `-1`, `a=0,1` |
| `A R_a` | `L_a A` | `-(-1)^a`, `a=0,1` |
| `B R_a` | `L_a B` | `-1`, `a=0,1` |
| `W W` | `B A` | `+lambda` |
| `W W` | `A B` | `-lambda` |
| `A R1` | `B R0` | `g` |
| `L0 L1` | `L1 L0` | `tau kappaL` |
| `R0 R1` | `R1 R0` | `tau kappaR` |

With `N=P_L1+P_R1`, `N_L=P_L1` and
`P_H=P_W+P_A+P_B`, the onsite term is

```
o = nu P_H + Delta(P_A+P_B) + tau(mu N + eta N_L).
h = h_rules + (o tensor I + I tensor o)/2
             + K sum_(a,b=0,1) |L_a R_b><L_a R_b|.
```

`bond7_background.py` implements this independently of the scalar
resolvent. Its optional `zeta` input is **zero for this candidate**.
The literal count is eleven Hermitian off-diagonal transitions, or
twenty-two directed matrix units, plus the displayed onsite and penalty
projectors. Splitting the two swaps into real and imaginary Hermitian
generators does not reduce the number of physical rules.

Every rule preserves the total charge, head number, and the number `F`
of forbidden `L_a R_b` pairs. The latter is checked in all four-site
contexts and is also immediate from the category patterns in the table:
walks replace `H R` with `L H`; the remaining transitions preserve their
letter categories. Thus the `F=0` sector is exactly invariant, including
at finite `K`. This does not by itself establish global ground-sector
selection at nonzero port and nonzero background controls.

## Code, normalization, and exact physical control map

A cell has `n+1` physical sites and words
`L_(a_0)...L_(a_(j-1)) H R_(a_j)...R_(a_(n-1))`,
`j=0,...,n`, `H=W,A,B`. Its vacuum code uses the orthonormal embedding

```
G|a> = sum_j v_j |j;a>,
v_j = sqrt(2/(n+2)) sin(pi(j+1)/(n+2)).
alpha_clock = v_0 = v_n,
tau = lambda^2 alpha_clock^4 g^2.
```

Set `Delta=2-2cos(pi/(n+2))`. After the parity gauge on the A carrier,
the scalar charged Hamiltonian above the vacuum is
`H_car=2I-adjacency(path_(n+1))`. Let
`R=(H_car tensor I+I tensor H_car)^(-1)`,
`s=(n,0)`, `x=R|s>`,
`U_j=(|j><j| tensor I)x` and
`V_j=(I tensor |j><j|)x`, for `j=0,...,n-1`.
The quadratic intercell hopping in units `tau` is

```
T_ij = -2 U_i^T R V_j.
```

The combined generated onsite quadratic term cancels. The actual weak
physical controls project to

```
p_i = sum_(j>i) v_j^2,
a_i = sum_(j>=i+2) v_j^2,
b_i = sum_(j<=i) v_j^2,
M_ii = mu + eta p_i,
M_(i,i+1) = kappaL a_i + kappaR b_i,
M_(i+1,i) = conjugate(M_(i,i+1)),
M_ij = 0 for |i-j|>1.
```

These statements are checked on the complete Fock space, including
complex swaps; they are not inferred only from one-particle levels.
The symbol is `h(k)=M+T exp(ik)+T^T exp(-ik)` in unit-cell momentum.

For `n=3`, put `u=(5-sqrt(5))/20` and
`p=(1-u,1/2,u)`. The left/right swap profile matrix is
`[[1/2,u],[u,1/2]]`, with nonzero determinant `(7+sqrt(5))/40`.
Consequently independent complex swaps produce any two adjacent hopping
entries. The two diagonal controls produce arithmetic diagonals; they
do not produce every three-by-three Hermitian matrix.

## The certified n=3 tuple

In units `tau`, use the exact rational matrix

```
M = 10^(-6) * [[-25212, -22573+2i,      0],
              [-22573-2i, -33668, 12062+4i],
              [       0, 12062-4i, -42124]].
```

Define `alpha=-33668/10^6`, `beta=8456/10^6`,
`b0=(-22573+2i)/10^6`, `b1=(12062+4i)/10^6`. The physical controls are
exactly

```
eta = beta(5-sqrt(5)),      mu = alpha-eta/2,
kappaL = [(1/2)b0-u b1]/(1/4-u^2),
kappaR = [(1/2)b1-u b0]/(1/4-u^2).
```

Their decimal values, for reading rather than defining the tuple, are
`mu=-.04535390459113089`, `eta=.02337180918226178`,
`kappaL=-.056099316004715585+1.9368137895451866e-6 i`, and
`kappaR=.03962946959457919+7.4646778345456075e-6 i`.
`Delta=(3-sqrt(5))/2` and `alpha_clock^4=(3-sqrt(5))/40`.
Here `lambda,g,nu,K` still require a complete finite-coupling and
ground-sector budget; formal coefficient calculations set `lambda=g=1`
as expansion labels, not as a certified microscopic tuple.

`exact_seed7_n3.py` computes the rational `T`, sets `t=tan(k/2)`, and
forms the exact real degree-six polynomial
`P(t)=det[(1+t^2)h(k)]`. Six disjoint strict rational sign changes
exhaust its degree. All roots are therefore simple and real, and the
nonzero leading coefficient excludes a missed root at `k=pi`.

| Certified quantity | Lower bound or value |
|---|---:|
| Number of simple Fermi points | 6 |
| Root separation, unit-circle chord | `>.723486424456` |
| Distinct unordered pair sums, including repeated indices | all 21 |
| Pair-sum separation, unit-circle chord | `>.0342026297100` |
| Absolute physical slope in units `tau` | `>1.67534712766e-7` |
| Independent six-real-control box halfwidth | `1e-13` |
| Pair-sum chord throughout that box | `>.0296240989104` |

The box varies `mu,eta,Re/Im(kappaL),Re/Im(kappaR)` independently and
keeps the scalar carrier mass fixed at two. It is a conservative
sufficient box, not an estimate of the necessary tuning width.
The proof uses `||delta M||<=6 epsilon` and the determinant variation
bound `(||h||+6 epsilon)^3-||h||^3` to preserve six rational endpoint
signs. Exact unit-circle disc bounds then preserve the pair margins.

For the velocity bound, at a root
`|d(det h)/dk|=|P'(t)|/[2(1+t^2)^2]`. Dividing by an upper bound for
`||h||^2` bounds the physical zero-eigenvalue slope from below. No
congruence eigenvalue is treated as a physical velocity.

Numerically the momenta are approximately
`(-2.3177630643,-1.5774889468,-.5147149139,.5025774429,1.4856655026,2.4217239795)`.
The auditor finds three positive and three negative slopes, with minimum
absolute slope `1.2126651567e-6 tau`. All crossings occur in the same
ordered band; it has three Fermi seas. Ordered vacua and filled bands
are not counted as additional central charge.

The independent auditor derived a degree-six certificate without
importing this author's code and confirmed the physical control map and
the velocity-bound argument. See
`../independent_audit/` for its independent artifacts.

## IAS literal full-Fock validation and generated interaction

The manager submitted and fetched the completed n=3 pilot (Slurm
17797354, exit `0:0`), preserving sources and accounting in
`../data/d7_n3_pilot/`. It enumerates 9216 literal padded two-cell words,
4096 excited-pair words and all 64 payload Fock states. It builds the
physical bond before taking the port resolvent. The first local n=1
smoke run was only a small code validation.

| Check | Observed discrepancy |
|---|---:|
| Leakage from the fixed-cell word basis | 0 |
| Full-Fock quadratic reconstruction, divided by max hopping | `1.061e-15` |
| Combined generated onsite quadratic term, divided by max hopping | `5.303e-16` |
| Exact rational scalar `T` vs literal `T/alpha_clock^4` | `1.041e-17` |
| Full-Fock constant+quadratic+quartic reconstruction of order `lambda^2 g^4` | `8.674e-19` |
| Physical background-control projections on all 8 one-cell payload states | at most `4.441e-16` |

The quartic is nonzero. Its two-particle coefficient matrix has norm
`.06412165730` after dividing by `alpha_clock^4`; this is not a
many-cell interaction norm. All odd conversion orders through three
vanish. Neither the quartic nor its sign was chosen independently of the
literal bond. Nonresonant bare pair sums remove the earlier seed's
particular resonant transfer problem at leading momentum order; dressed
momenta, all-scale errors and infrared matching still need control.

The pilot deliberately also projected an optional `zeta|WR1><WR1|`
control to test its algebra. `check_d7_n3_output.py` separately verifies
the actual certified candidate with `zeta=0`, including its unchanged
eleven Hermitian transitions and absence of the extra diagonal bond
monomial. The optional readout is not part of the result above.

## The d=8 trial and its scoped failure

`bond8.py` uses `L0,L1,R0,R1,W,A,B,XA`, where `q(XA)=-1`.
It keeps the nine-state W/A/B/XA walks and only the A/XA endpoint
switches. The two ports are
`WW -> XA B` with amplitude `lambda exp(-i pi/4)` and
`WW -> B A` with amplitude `rho lambda exp(+i pi/4)`.
Conversion is `A R1 <-> B R0`. The rule table in `bond8.rules` is
complete; no absent XB state is implicitly retained.

Both ports are needed for a two-conversion intercell exchange: with
only one source species ordering, the exchanged species cannot return
to that source at order `g^2`. One express rail preserves exact charge
and legal-sector invariance but does not inherit the two-species
onsite-bounce cancellation of the nine-state design.

The completed IAS pilot (Slurm 17797326, exit `0:0`) used
`a=Delta+2cos(pi/(n+2))=4`, `D=4`, `rho=1`, `sw=1`,
`td=phiA=f=0`, and formal `lambda=g=1`. Its full-Fock `g^2`
term is Gaussian and its `g^4` term has a nonzero quartic, reconstructed
on every payload state. The direct Hermitian bound

```
dist(0,spec(mu+T exp(ik)+T† exp(-ik)))
    >= min|eig(mu)| - 2||T||_2
```

gives positive lower bounds `5.4127289426e-7` at n=2 and
`7.3061897168e-7` at n=3. These are floating coefficient checks at the
stated tuples. They substantiate the zero-field failure without using
ill-conditioned generalized roots. Scaling that pencil still leaves
one nonfinite n=3 diagnostic root, recorded explicitly and unused.
No uniform-field scan, complete rho search, or family-wide no-go is
claimed. See `d8_nozero_bound.json` and `check_d8_output.py`.

At zero port and zero background field, the d8 token-energy comparison
has the sufficient, length-independent bound
`E_charged(m)>=E_W(m)+Delta_min-|sw|-|td|-|g|` for `D>=0`.
Before switches/conversion each charged path is a gauge copy of the
vacuum path; endpoint switches have norm at most `|sw|+|td|` and the
conversion is a matching of norm at most `|g|`. With a positive margin,
the usual zero-port vacuum length selector applies. This does not
establish its nonzero-port ground sector. The main team records the
separate selector and perturbation work in `../SELECTION.md`.

## Simplicity, restricted searches, and the arbitrary-n gap

The n=3 seven-state extension saves two physical states relative to the
original frozen nine-state alphabet. It changes one matched complex
swap coefficient into two independent complex coefficients; it adds no
monomials to the n=2 background-control seed. The weak control space has
six independent real parameters. The complete displayed physical
family has twelve independent real coefficients including the common
walk scale (`nu,Delta,g,lambda,K` plus the six weak controls), hence
eleven after fixing that positive scale. The certified schedule relates
several of them; those relations do not erase literal operators.

After removing the common weak scale `tau`, the magnitudes of the actual
diagonal coefficients `mu+eta,mu` and complex matrix-unit amplitudes
`kappaL,kappaR` span a factor about `2.55205`. In the real Hermitian
swap-generator basis, the small imaginary coefficients give a spread
about `28964.7`. Thus similar complex magnitudes do not remove the small
chiral phases. A full microscopic ratio is not supplied without a
chosen and justified finite `lambda,g,K` tuple. The small physical
velocities are a separate emergent scale.

The matched-swap four-real-control n=3 family was probed by a bounded
target-root search and a small sign-margin optimization without a pass.
That is not a no-go; the complementary researcher records the stronger
matched-control analysis. The positive result above is for independent
left/right swaps. An earlier exploratory six-root matrix with a third
diagonal `WR1` control was superseded by this same-monomial point; its
extra term is not needed.

**ALL_N remains open.** At general n the physically available onsite
matrix is exactly the six-real-parameter tridiagonal image displayed
above. It cannot be replaced by a freely chosen n-by-n Hermitian
matrix. The needed next mechanism is a construction of
`mu_n,eta_n,kappaL_n,kappaR_n` within that image giving `2n` simple
Fermi points and quantitative nonresonance margins for every n, or a
correctly scoped obstruction. The two finite members do not imply it.
Even such a leading-band theorem would still need finite-coupling
ground-sector selection, volume-uniform low-energy reduction, dressed
momentum/velocity control, and identification of a unitary compact CFT.
The growing carrier and clock lengths make these budgets nonuniform.

## Reproduction

The exact certificate needs only the Python standard library:

```
python3 contrib/unbounded_smaller_d_20261128/candidate_checks/exact_seed7_n3.py
```

The full-Fock IAS commands and actual source snapshots are recorded by
the manager in `../RUNS.md`. Post-fetch checks use numpy and scipy:

```
python3 contrib/unbounded_smaller_d_20261128/candidate_checks/check_d7_n3_output.py contrib/unbounded_smaller_d_20261128/data/d7_n3_pilot/full_fock7_n3.json
python3 contrib/unbounded_smaller_d_20261128/candidate_checks/check_d8_output.py contrib/unbounded_smaller_d_20261128/data/d8_pilot/full_fock8_n23.json
```

The exact certificate takes about `.014 s` locally. The scripts report
the literal runtime and numerical residuals; heavy many-body work is
submitted only by the manager to IAS. All Git mutations are also
reserved for the manager.
