# First monitored results of the five-team unbounded-c campaign

2026-11-28. Coordinator synthesis of the five manager chats listed in
[REGISTRY.json](REGISTRY.json). All five actually launched two researchers
and a dedicated auditor, explicitly selecting GPT-6 Astra / Max. Their
successful launch records are in the linked PROGRESS files. An independent
agent calculation is not independent human review.

**No microscopic unbounded-c theorem or minimal physical dimension has
been established.** The modified d=9 family retains the strongest existing
arbitrary-n leading-band result. The new d=7 result below is a finite
two-mode seed, not an arbitrary-c family or a measured c=2 microscopic CFT.
See the [overview](README.md) for the hypotheses and evidence ladder.

## 1. A concrete seven-state route has opened

Team A added physical LL/RR bit swaps and L1/R1 fields to a seven-state
single-rail bond. The basis is exactly `L0,L1,R0,R1,W,A,B`; there is no
unaccounted marker or vacancy. Its independent auditor checked 1,078 local
contexts and the frozen-boundary, charge and head-number invariants.
The two-cell, two-flavour calculation keeps all 576 literal states in
its relevant block and all payload occupations. The second-order
nonquadratic residual is about 2.1e-17; the fourth-order interaction is
nonzero and is retained.

The reciprocal seed has exact leading roots specified by
`cos(k)=-7/15,13/15`. Its opposite-root pairs resonate. A physical chiral
swap supplies an escape: at logical imaginary coupling `delta=1/10000`,
the four roots are approximately

```
-2.1193978533, -0.4608333182, 0.5959486784, 1.9842824930.
```

Exact arithmetic isolates four simple roots and certifies a chord distance
greater than 1/4 between all distinct unordered pair sums, including
repeated indices. Team B independently reconstructed the hopping matrix
and cross-checked this finite seed. This is substantially more than a
one-particle guess, but still a leading-order statement. The reciprocal
seed's tested interaction fails its leading stability criterion; that
negative result is specific to the reciprocal case and its approximation.

The coordinator assigned the next test: extend the **same physical control
family** to n=3. At n=2 the controls span all Hermitian 2-by-2 onsite
matrices; they do not provide arbitrary n-by-n matrices as n grows.
Counting available controls alone is not an obstruction to many roots.
Team A is testing the extension and Team B is auditing its accessible
matrices. Full nonzero-port sector selection and microscopic IR matching
remain separate tasks. Added swap/field terms and coefficient hierarchy
must be counted when comparing simplicity with d=9.

Sources: [Team A](../unbounded_smaller_d_20261128/README.md),
[independent full-Fock and root audit](../unbounded_smaller_d_20261128/independent_audit/audit_d7_n2.json),
[Team B interface](../unbounded_minimality_20261128/INTERFACE.md).

## 2. There is no nine-state minimality argument from reflection alone

For a logical free symbol with `T=J S`, `J=J*=J^-1`, `S>0`, write the
cross-parity block of S as B. Team B proves that the zero-onsite model
has free `c=n-2 rank(B)`. The previously discussed parity count requires
maximal rank of B. A scalar field can also open four simple roots even
when B has maximal rank. The team supplied an open interval of such
examples and independently checked the algebra. This does not assert
that an arbitrary chosen S occurs in the seven-state carrier.

Other checked restrictions have explicit scope: microscopic quadratic
q-orbital range-R chains with isolated linear zeros satisfy `c<=qR`;
exact contiguous blocking of growing A-site qubit cluster strings costs
at least A-1 qubits per block; and conserved rank-one onsite markers at
bounded gaps cut a nearest-neighbour chain into independent finite
segments. None excludes every interacting model at d=2,...,8.

The only dimension-only exclusion established here is d=1. Compactness
still needs a local bound near every limiting bond. Even a normalized
nearest-neighbour XX chain can have velocity tending to zero while its
nonzero coefficient spread tends to two. That is a fixed-c example
showing why simple coefficient ratios do not supply a velocity floor.

Sources: [reflection proof](../unbounded_minimality_20261128/audit/REFLECTION.md),
[compactness and marker hypotheses](../unbounded_minimality_20261128/COMPACTNESS_AND_MARKERS.md),
[checked restrictions](../unbounded_minimality_20261128/README.md).

## 3. The d=9 interaction budget is sharper, but matching is still open

Team C independently proved a finite Gaussian bound in terms of
`eta=||V0^(-1/2) E V0^(-1/2)||`. The covariance eigenvalues lie between
`sqrt((1-eta)/(1+eta))` and its reciprocal, without an additional velocity
ratio penalty. At eta<=11/61 all neutral integer vertices of squared
norm at least six have dimension at least 5/2. Bilinear and quartic
nonforward channels still require momentum control.

A second all-n local improvement controls the actual L1 readout's effect
on endpoint visibility: the mixed fourth-order bound is proportional to
visibility zeta times a polynomial in n, replacing a loose sqrt(zeta)
term. Neither improvement removes the unintegrated auxiliary coupling
or proves all-scale RG. The actually generated pair-transfer quartic
is nonzero and must be kept.

The theory and numerical teams found that the old moderate coefficient
test point has no intended four-root spectrum. Their replacement D=8
point has four leading roots and can satisfy the sector selector, but a
representative physical velocity is about 4e-32. It is a coefficient
diagnostic, unsuitable for ordinary double-precision microscopic gap
fitting. A distinct, more resolvable point is being tested by Team D;
the conservative selector theorem does not apply to that point.

Sources: [Gaussian proof](../unbounded_d9_ir_20261128/GAUSSIAN_BUDGET.md),
[finite-order budget](../unbounded_d9_ir_20261128/FINITE_COUPLING.md),
[parameter scope](../unbounded_d9_ir_20261128/INTERFACE.md).

## 4. Numerical checks and their actual scope

The d=9 calibration completed on IAS as job **17797308**, exit `0:0`,
five seconds on one CPU. It reproduced all six groups of prior literal
and coefficient checks. The n=2 hopping relative error was 3.1e-16;
the n=1 finite-coupling error decreased by about 64 when lambda was
halved, consistent with the sixth-order remainder. These are calibration
results, not a new central-charge extraction. New periodic-sector and
competing-tiling checks are in progress; a failed JSON serialization
attempt is documented separately and is not counted as a successful run.

For the original d=10 mobile model, the N10 reproduction and N12
continuation both completed with exit `0:0` on one CPU. The coordinator
reran the artifact verifier, including source archive hashes, Slurm
accounting, ground-vector checks, response residuals and tolerance changes.

| N=V | Gap-space states | t T_N (local response) | t gamma_N(2pi/N) | True relative response residual | Solver time |
|---:|---:|---:|---:|---:|---:|
| 10 | 92,378 | 0.09059470494 | 0.10220945174 | 7.29e-13 | 0.60 s |
| 12 | 1,352,078 | 0.09200601294 | 0.10268929842 | 7.37e-13 | 6.69 s |

N12 peak process memory was about 626 MB. N10 agrees with the saved
reference to 2.4e-14. The efficient compact-basis implementation now
justifies an N14 resource estimate and, if it fits, one further IAS
continuation. These sizes probe the free vacancy bath. N12 and N14 do
not contain exact period-10 background harmonics and cannot be relabelled
as target-defect or microscopic CFT measurements.

Sources: [d9 run ledger](../unbounded_d9_numerics_20261128/RUNS.md),
[d10 artifact verification](../unbounded_d10_numerics_20261128/results/VERIFICATION.json),
[d10 verifier](../unbounded_d10_numerics_20261128/verify_results.py).

## 5. A narrower route to the d=10 selector

Team E found a signed cancellation for the actual balanced replacement
`(10,10)->(9,11)`, retaining the unchanged exterior and quantum clocks.
Its rational interval source certificate bounds the adverse static
second-order coefficient by `0.0107 T_N`. It also gives `0.011 T_N`
for the specified finite-J second-cumulant expression with distinct clock
denominators retained. The unchanged period-10 background contribution
has favorable sign. Independent source reconstruction checks the Fourier
identity; the team's claim ledger records the full audit scope.

This reduces that particular comparison's need to bound individual
nonzero period-10 harmonics. A uniform bound on T_N, the higher connected
cumulants at physical coupling, other defects, charged sectors and
finite-port matching remain open. The new finite-size response table
does not prove any of these uniform statements.

Source: [balanced-defect result and exact scope](../unbounded_d10_numerics_20261128/theory/RESULT.md).

## Coordination and next decisions

The five managers own disjoint contribution folders and synchronize Git
under a common atomic lock. The coordinator owns shared top-level summaries.
The first follow-ups are: n=3 for the same seven-state bond and an independent
control-family audit; actual finite-g interactions and three-cell d=9 spectra;
and a measured N14 response continuation plus the remaining d10 uniform
response/remainder questions. Successful finite seeds and pilot runs are
kept distinct from a microscopic unbounded-c conclusion.
