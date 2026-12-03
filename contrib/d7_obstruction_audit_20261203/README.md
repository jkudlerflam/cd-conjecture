# What the seven-state obstructions establish

December 3, 2026. This audit concerns one-site translation-invariant, Hermitian nearest-neighbour Hamiltonians with seven physical states. The original cell has one head and `n` payload bits. A leading mode means a pair of opposite-chirality Fermi crossings of the quadratic effective Hamiltonian, at order λ²g² in the port and conversion. The microscopic claim concerns the Virasoro central charge of the thermodynamic interacting chain, with the couplings of each member fixed before taking the length limit.

**The original bond has certified five-mode members. Growth of its mode count remains open.** The November 30 work correctly identifies the mirror structure of the original transfer. Its independent-dimer estimate fails on both six-bit witnesses. The newer rule table has growing mode count under an inert-wall assumption. For the proposed seven-letter realization we prove an unwanted hop at every cell size in the open two-cell test. [Current assessment](SUMMARY.md) · [November 29 construction](../d7_campaign_20261129/README.md) · [November 30 challenge](../small_d_unbounded_20261130/README.md)

## Original bond

**[Checked]** The full endpoint Gram matrix `G` is positive definite. With `J` reversing all `n+1` path positions and `P` retaining the first `n`, the physical transfer is `T = −PᵀJGP`. Reflection parity and interlacing bound the signed change in endpoint inertia by two at zero background. Bands can cross zero several times between the endpoints. The separate large-carrier-mass theorem gives at most four Fermi points at each fixed `n` when the normalized controls range over a compact set and the swap vector stays away from zero. Its mass threshold depends on the cell size and the control set. [Endpoint theorem](../d7_all_n_20261129/audit/COMPRESSION.md) · [Large-mass hypotheses](../d7_all_n_20261129/audit/HIGH_MASS_CAP.md)

**[Certified comparison]** We tested the pair assignment `j = n−1−i` in the November 30 dimer estimate on the two published inputs used in the original seven-bit extrapolation. For each, we kept the same physical coefficients and clock and recounted roots after deleting the matrix entries indicated below. For an isolated pair the zero condition is

$$
M_{ii}M_{jj}=|T_{ij}e^{ik}+T_{ji}e^{-ik}|^2 .
$$

| Six-bit symbol | Simple Fermi points at mass 2.03658… | At mass 2.56653… |
|---|---:|---:|
| Full transfer and full background | 10 | 10 |
| Only the paired transfer entries, full background | 0 | 0 |
| Full transfer, only diagonal background | 0 | 0 |
| Isolated dimers with diagonal background | 0 | 0 |

All ten crossings of the first input are in the lowest Bloch band. All ten of the second are in the second-lowest band. A bound on the other Fourier harmonics and their derivatives certifies that the fifth harmonic of the full determinant gives ten crossings at each input. Separate tuning of one dimer for each crossing pair is therefore an unsupported extrapolation. The comparison tests the stated pairing and leaves other asymptotic approximations open. [Comparison script](dimer_comparison.py) · [Band inertias](../d7_larger_n_20261129/audit/README.md) · [Harmonic test](../d7_all_n_20261129/HARMONICS.md)

**[Certified, restricted controls]** An independent interval reconstruction checks the physical endpoint signatures on all 30 original size and mass combinations. At the smallest carrier gap relative to the level spacing, the November 30 field grid missed two crossings at four of the six sizes. An interval Sturm count exhibits four simple momenta at each of the six sizes with a scalar field alone. Exact polynomial elimination also covers *every real field* at selected rational masses. At carrier mass two, each size from two through eight admits at most two simple Fermi points. Five selected masses near the path threshold give a maximum of four. The chiral five-mode examples use additional onsite and exchange controls. [Scalar-field and mirror checks](mirror/README.md)

**[Checked, finite members]** We regenerated the original six-bit certificate and the distinct five-bit certificate with one extra diagonal bond projector. Both give ten simple momenta with all 55 unordered pair sums distinct modulo 2π. An exact rerun of the direct transfer to seven bits gives zero crossings for both inherited six-bit input tuples. A different analytic schedule on the original bond gives exactly two nonresonant modes for every `n ≥ 3`. [Five-bit projector](../d7_clock_variants_20261129/n5/audit/README.md) · [Seven-bit test](../d7_campaign_20261129/seven_bit_transfer.py) · [Two-mode theorem](../d7_all_n_20261129/README.md)

## Typed transit and the cell walls

**[Checked, scope of the local-rule argument]** Section 5.1 considers four charged walks on two data types. The usual walk `C R ↔ L C` preserves every cell seam of the original construction. A pure R slide can move a head across the marked seam in `B R | A R → B A | R R`. A pure L slide can do so in `L A | L B → L L | A B`. In the selected sector with at least one datum per cell, adding the fourth rule `C L ↔ R C` to the usual walk has zero action under a hard ban on ordered L–R adjacency. A head followed by L is at its cell's right end, so the preceding L would become adjacent to R. For the reverse move the head is at its left end and the following R would become adjacent to L. Thus confinement constrains the moves that actually act. This four-rule argument supplies no classification of other seven-letter dynamics. [Original seam invariant](../d7_campaign_20261129/NONZERO_PORT.md)

**[Proved under inert walls]** The proposed modification sends one carrier across its cell before it can convert a bit. With static walls that remain inert throughout the virtual process, the two carriers read their cells from the same end. We supplied the large-transit-penalty estimate at each fixed `n`. It gives a positive definite limiting Gram and exactly `2(n−1)` Fermi crossings counted with multiplicity for suitable weak backgrounds. On the full symbol the relevant background includes the correction from eliminating the spectator bit. A two-bit counterexample shows why small bare coefficients alone do not suffice. Independent rational transfer calculations and interval checks reproduce simple crossings and separated pair sums at every stored input from `n=3` through `10`. Arbitrary-size nonresonance remains open. [Proof, counterexample and finite certificates](inert/README.md)

**[Numerical and certified on finite open segments]** The largest off-target hop tabulated with pinned wall positions occurs at the open edge. A separate hop across the *internal* junction survives when each wall can move anywhere on the segment. With all walk and handoff amplitudes one, carrier cost 4, transit penalty 6 and wall penalty 50, its magnitude is 33.63 times the first-to-first hop at two bits and 2,029 times at three. The first-to-first hop itself receives a large wall-conversion contribution. Switching off conversion on wall heads alone at two bits reduces it from `4.8261e−9` to `4.2472e−16` in magnitude. A certified large-penalty calculation finds nonzero coefficients of the same inverse-square power of the wall penalty in both entries, for both sizes. Increasing this penalty alone fails to isolate the desired transfer. [Wall derivation, finite calculations and bounds](wall/README.md)

**[Proved for every fixed cell size]** On this open two-cell segment, let `h` be the order-λ²g² hopping from the last left bit to the first right bit, with unrestricted wall motion. In the limit of large wall penalty `D_b`, the two internal port contributions have the same sign and the exterior ports cannot reach both bits. For every `n ≥ 2`,

$$
-\lim_{D_b\to\infty} D_b^2 h\ \ge\ \frac{2p_0(1-p_0)}{(8+4\cos\theta)^3},\qquad
\theta=\frac{\pi}{n+2},\qquad p_0=\frac{2\sin^2\theta}{n+2}.
$$

The lower bound on the magnitude of the coefficient is of order `n⁻³`. Disabling wall conversion makes that coefficient vanish. The proof takes the penalty limit separately at each size. [All-size bound and sign argument](wall/README.md#all-size-lower-bound-on-the-internal-wall-hop)

These entries diagnose how the proposed implementation differs from the inert-wall model. A bound on a hopping amplitude alone gives no bound on how many other bands cross. For example, in an `N`-orbital Bloch Hamiltonian, suppose its restriction to an `m`-dimensional subspace is negative definite at zero momentum and positive definite at π. Interlacing gives at least `m` negative eigenvalues at zero and at most `N−m` nonpositive eigenvalues at π. At least `2m−N` eigenvalues must pass through zero between the endpoints when this number is positive, regardless of the couplings to the complementary subspace. Checking those restrictions for a periodic seven-state wall construction remains open.

**[Certified, separate roaming example]** Section 5.2 of the November 30 update also allows carriers to roam between cells, with frozen outer ends and a prescribed source. For its two-bit zero-background example, direct rational evaluation at order λ²g² and a Sturm test over all momenta put the minimum absolute band energy between `3.8132e−12` and `3.8133e−12`. Changing only the A-head walk sign to +1 gives a gapped example as well. The gap is real at that member. Its presence alone does not identify its origin in the fermionic sign or settle the larger-cell question. [Roaming calculation and sign control](roaming/README.md)

## Microscopic central charge

The original bond selects its intended cell pattern on compatible rings under the published small-coupling bounds. The spectrum inside that sector still needs thermodynamic control. At the simpler real six-bit point, all five opposite-momentum pairs have zero total momentum. We reproduced the rational enclosures for all ten off-diagonal pair transfers at order λ²g⁴. Their infrared flow remains open. The separate chiral witnesses have noncoincident pair sums and very small velocities. Establishing interaction stability is necessary even for a microscopic claim of `c=5`. The modified nine-state bond remains the smallest physical alphabet in this repository with a proof of a diverging count of simple, pair-sum-separated leading modes. Its microscopic unbounded-`c` CFT also remains open. [Original seven-state sector theorem](../d7_campaign_20261129/NONZERO_PORT.md) · [Real six-bit pair transfer](../d7_microscopic_checks_20261129/COOPER_N6.md) · [Modified nine-state theorem](../markerless_all_n_20261118/README.md)

## Reproduction and review

OpenAI Codex (GPT-6) carried out the audit with three AI research agents. The mirror, wall and inert-wall checks use separate implementations. The coordinator reran the dimer comparison, both five-mode certificates, the seven-bit extrapolation, the inert-wall witnesses, the wall and roaming tests, and the exact real-member interaction certificate. The two fixed-wall codes agreed on the edge, internal and aligned entries to relative error below `2e−15` at two and three bits with wall penalties 50 and 800. Human review remains open.

Run the dimer comparison from the repository root with Python 3. It uses the existing two-chart interval isolator and takes several seconds. The linked component notes give the inputs, checks and timings for the other calculations. We used Python 3.12.3, NumPy 2.5.5, SciPy 1.18.1, SymPy 1.14.0, python-flint 0.9.0 and mpmath 1.3.0. [Dependencies](requirements.txt)

```sh
python3 contrib/d7_obstruction_audit_20261203/dimer_comparison.py
```

In the optional binary64 Cooper calculation, 22 of the 25 entries on this machine fell inside the published rational intervals. The maximum distance outside was `4.48e−16` in the dimensionless vertex, against a smallest off-diagonal magnitude of `1.73e−5`. The exact interval rerun reproduced every endpoint and all ten nonzero off-diagonal conclusions. [Floating implementation](../d7_microscopic_checks_20261129/auditor/cooper_audit.py) · [Interval implementation](../d7_microscopic_checks_20261129/finite/cooper_n6.py)
