# The c–d conjecture

Latorre and Sierra ([arXiv:2403.17242](https://arxiv.org/abs/2403.17242), J. Stat. Mech. (2024) 113103) conjecture that a critical, translation-invariant, nearest-neighbour Hermitian chain on (ℂ^d)^⊗L flows to unitary CFT(s) with total central charge c ≤ d − 1. The bound is saturated by the SU(d) Uimin–Lai–Sutherland chain h = P (the swap), whose IR is SU(d)₁ with c = d − 1, so the conjecture is equivalent to c_max(d) = d − 1.

This repository is a shared notebook for proving or refuting it. Everything we know goes here, and everyone with access pushes to and pulls from it as the work develops. Maintained by Jonah Kudler-Flam.

## How to use this repository

### 1. Getting oriented

Read [STATUS.md](STATUS.md) first. It lists the main results and what is open, on one short page. The earlier long version, with the main construction written out step by step and a glossary of the run labels (C1 to C12, G1, route A and B, and so on), is kept in [STATUS_DETAIL.md](STATUS_DETAIL.md). [REPORT.md](REPORT.md) is the chronological record behind it, organized as follows.

- §1 states the conjecture precisely.
- §2 surveys the literature.
- §3 analyzes the proof routes.
- §4 and §5 give the verdict and the next calculations as of 2026-10-21. Both are superseded by STATUS.md.
- §6 records provenance.
- §7 and §8 give the results of the first model campaigns.
- §9 is the log of the campaign of 2026-10-27: the cell construction, the small-d searches and the infrared analysis.

[lit.md](lit.md) is the literature map. Every claim in this repository carries a tag saying how it was established, so check the tag before relying on it.

For the relation between vacuum multiplicity and central charge, start with the Néel chain and follow the counting through the frozen nine-state construction and the qubit data. [Translation symmetry breaking and central charge](contrib/translation_breaking_and_c_20261207/README.md)

### 2. Getting a copy and staying in sync

```bash
git clone https://github.com/jkudlerflam/cd-conjecture.git
cd cd-conjecture
```

Before you start any work, pull with rebase so your work sits on top of everyone else's:

```bash
git pull --rebase
```

At meaningful checkpoints (roughly every 30 minutes during longer sessions)
and before finishing, commit in small pieces, pull again, and push:

```bash
git add <files>
git commit -m "Short description of what changed"
git pull --rebase
git push
```

If the push is rejected because someone else pushed first, run `git pull --rebase` again, resolve any conflicts, and push. Everyone with write access works directly on `main`. If you don't have write access, fork the repository and open a pull request.

Every project chat follows this routine under [AGENTS.md](AGENTS.md). Preserve
other chats' edits and verify that the branch is synchronized before finishing.

### 3. Adding a result

Each new piece of work gets its own folder, `contrib/<short-name>/`. Copy [contrib/_template/README.md](contrib/_template/README.md) into it and fill it in.

- State the claim with every hypothesis.
- Give its status: proved, numerical, heuristic, or refuted.
- Say who checked it and how, including any AI assistance and the model used.
- Say how to reproduce any numerics.

Put the code and data in the same folder. Add a short dated paragraph at the top of [UPDATES.md](UPDATES.md) and a short section to REPORT.md. Edit the summary in "Where things stand" below only if the overall picture changes, and keep it short.

### 4. Discussing

Use [GitHub issues](https://github.com/jkudlerflam/cd-conjecture/issues) for open problems, proposed attacks, and claims that need an independent check. Keep one question per issue and link the files or commits it concerns. The open problems listed below are good starting points.

### 5. Running the existing code

The code is plain Python and needs numpy and scipy unless a folder says otherwise. Each `codex/work_*/` folder holds the scripts, data and write-up of one run, and its report or README says how the scripts were run and how long they took. `codex/work_C4_D2/` and `codex/work_C4_D3/` also contain SLURM scripts for larger scans. To rerun a whole calculation from scratch, use the matching problem statement in `specs/`.

### 6. Conventions

These are spelled out in [CONTRIBUTING.md](CONTRIBUTING.md). In brief, tag every claim, name which central charge you mean (Virasoro c, or c_eff for non-compact or non-unitary limits), and keep files under about 50 MB. Never commit passwords, tokens or other private data.

## Where things stand

Last updated 2026-12-19. The conjecture $c\le d-1$ remains open. At $d=2$ there is a numerical candidate with $c\simeq2$. At $d=3$ an [exact period-1379 chain](contrib/d3_flat_wall_20261219/LARGE.md) has 687 free logical qubits per cell at fixed couplings, [optimal for static walls with a quadratic qubit bulk](contrib/d3_flat_wall_20261219/CAP.md). Their dynamics remain open. With longer range, [a different qutrit chain](contrib/d3_range5_20261219/README.md) on five consecutive sites has unbounded leading free charge. At $d=4$ a [26-bit nearest-neighbour example](contrib/d4_bidirectional_20261219/THIRTEEN.md) reaches leading free charge thirteen, with physical period 30 order and interval entropy $(13/3+o(1))\log\ell$ on $30\ell$ sites in a moving window. A simpler [eighteen-bit nearest-neighbour example](contrib/d4_bidirectional_20261219/NINE.md) attains leading free charge nine with [19 reversible pairs](contrib/d4_bidirectional_20261219/NINETEEN.md) and four ratios sharing a 65-digit denominator. Its [period 22 wall order](contrib/d4_bidirectional_20261219/ORDER.md) survives at sufficiently separated fixed couplings. Its [physical entropy](contrib/d4_bidirectional_20261219/ENTROPY.md) is $(3+o(1))\log\ell$ on $22\ell$ consecutive sites in a moving window. A [twelve-bit nearest-neighbour example](contrib/d4_crossings_20261219/TWELVE.md) attains leading free charge six with finely specified couplings. It has [period 16 wall order](contrib/d4_crossings_20261219/WALLS.md) at sufficiently separated fixed couplings. A [different two-rate four-state chain](contrib/d4_speed_control_20261219/TWO_RATES_LIMITS.md) gives physical interval entropy $(13/6+o(1))\log\ell$ on $16\ell$ sites in a moving window. At $d=5$ a [nearest-neighbour chain](contrib/d5_recorded_20261219/README.md) gives unbounded leading free charge and has marker order at sufficiently separated fixed couplings. A [five-state variant](contrib/d5_recorded_20261219/ALL_EVEN.md) has arbitrarily many nonresonant leading Majorana modes. Its [37-pair version](contrib/d5_recorded_20261219/ALTERNATING_LIMITS.md) has fixed-coupling marker order and a moving entropy window. At $d=6$ a nearest-neighbour chain has arbitrarily many nonresonant leading Majorana modes and long-range marker order at sufficiently small fixed coupling. Seven- and eight-state chains also select their required wall spacing at fixed couplings. The original seven-state trimer has a low-energy state at a different momentum at fixed couplings. The microscopic infrared identification remains conditional. A proposed replacement bound is proved in several classes.

At $d=10$ the [two markerless vacancy lifts](contrib/vacancy_seam_20261219/TEN.md) have a material sector gap at half filling and compatible occupied count, including the lift of the modified clock for every fixed $n$. At $d=24$ a [uniform vacancy defect estimate](contrib/vacancy_seam_20261219/DEFECT.md) selects the intended material cells at half filling and compatible particle count for sufficiently small fixed $J/t$. The unrestricted count has a [remainder rule](contrib/vacancy_seam_20261219/D24.md) at zero occupied chemical potential.

The working standard is theoretical physics (standard RG, controlled perturbation theory, calibrated numerics), not mathematical rigor. Nothing here has had independent human review, and a conditional infrared prediction is not counted as an established counterexample. [STATUS.md](STATUS.md) has more detail and the list of where help is most useful, [REPORT.md](REPORT.md) is the chronological record, and [UPDATES.md](UPDATES.md) keeps the dated announcements of each research round that used to sit in this section.

### d = 2: a candidate with c ≈ 2

At d = 2 the conjecture says c ≤ 1. One family of qubit chains reads c ≈ 2. Strong ZZ repulsion near its blockade field leaves a dilute gas of particles whose direct hop is tuned down to the size of the second-order next-nearest hop. The particles then move on a zigzag ladder with two band valleys, and the proposed infrared theory is a two-component Luttinger liquid. The family has two well-studied points.

| Bond | Evidence | Where |
|---|---|---|
| Large-blockade bond, and Pace's neighbour with hopping phase 1.53 (written out in STATUS.md) | Open chains read c = 2.00 from L = 128 to 256, converged in bond dimension, and 1.95 to 1.98 from 256 to 512 at χ = 2048. The effective model reads 1.99 to 2.00 on the infinite chain. | [STATUS.md](STATUS.md), REPORT §9.178 to §9.205 |
| Four-term chain Σ[((1+δ)/2) XY + ((1−δ)/2) YX + ZZ] − h Σ Z at δ = 3/16, h = 1.783 | Infinite chain 1.97 ± 0.01, open chains L = 96 to 384 1.96 ± 0.08, inside a narrow wedge below a chirality-ordering line. It lies in the same family, at V/Δ = 4. The c = 3/2 reading reported on November 18 was withdrawn the next day. | [contrib](contrib/d2_xy_yx_chirality_imps_20261118/README.md), [review](contrib/qubit_c2_status_20261123/README.md), REPORT §9.209b to §9.215 |

At both points the pseudospin Luttinger parameter exceeds one (K_s ≈ 1.4 to 1.6 and ≈ 1.8 to 2.0), which makes the backscattering between valleys irrelevant. What stands between this and a counterexample is mostly long-distance stability. The chain conserves only parity, and a number-changing term can lock the charge mode on scales beyond the reach of L ≤ 512. At Pace's phase-1.53 bond that term is detuned, and its coupling, measured there through the anomalous pair correlator and calibrated in an exact one-mode analogue, gives a locking length of at least 6900 sites against the 273 needed, so it does not lock there (under stated assumptions), while on the symmetric line it probably locks beyond about 10⁴ sites ([contribution](contrib/quartet_lock_bound_20261125/README.md), REPORT §9.224). The operators that carry the measured exponents are also not yet identified (REPORT §9.215 and the [list of missing measurements](contrib/qubit_ir_cft_team_20261123/TODO.md)).

On the four-term chain, [two reflected current pairs](contrib/qubit_p153_vertex_20261219/FOUR.md) with speeds near .054 and .317 fit covariance, energy and energy flux together within 2.07% raw error in both 256-site parities. Under the strip hypotheses, [a 5% correction still requires more than a threefold spread](contrib/qubit_p153_vertex_20261219/TILT.md) even allowing nonreciprocal propagation. With measured middle covariances fixed, a [shared current basis](contrib/qubit_p153_vertex_20261219/PARITIES.md) fits five derivative arrays, energy and flux in both 256-site parities at a certified optimum of 2.94738% relative error. [Predicting flux from energy and the derivative fit alone](contrib/qubit_p153_vertex_20261219/WICK_FOUR.md) misses by about 8%. The [128-site phase-1.53 flux](contrib/qubit_p153_vertex_20261219/PHASE128.md) fails a reflection test. Thermodynamic velocities remain open.

In the symmetric [second-order blockade gas](contrib/qubit_cluster_20261219/README.md), dimers and trimers unbind together at hopping ratio $u_c\simeq4.44743$. Near that point [larger clusters](contrib/qubit_cluster_20261219/PACKETS.md) preempt any fixed particle count at the vacuum threshold. The [binding curve](contrib/qubit_cluster_20261219/PARTICLE_CURVE.md) gives the gain per particle uniformly in cluster size near unbinding. Along a [tilted resonance](contrib/qubit_cluster_20261219/SHARP_COUNT.md) the first binding count grows as $0.02864616\ldots/|\theta|$ at small physical phase shift $\theta$. The [sharp dilute law](contrib/qubit_cluster_20261219/DROPLET.md) determines the leading vacuum shift and the limiting density jump near unbinding. The [repulsive crossover](contrib/qubit_cluster_20261219/BOSE.md) gives the continuum contact Bose pressure also for physical qubits in a joint scaling limit. At $u_c$ and zero chemical excess the [physical ground density](contrib/qubit_cluster_20261219/ATOM_PRESSURE.md) is asymptotic to $4.25415944\ldots|\epsilon|\sqrt{\log(1/|\epsilon|)}$ in the pairing ratio $\epsilon$. A [four-particle calculation](contrib/qubit_cluster_20261219/QUARTET_BOUND.md) fixes the next pressure correction near the shifted edge. At positive scaled temperature the [full limiting interval state](contrib/qubit_cluster_20261219/THERMAL_PHASE.md) is number diagonal even at zero tilt. Near the detuned transition at $|k|=O(\lambda)$, a [vacuum and Poisson mixture](contrib/qubit_cluster_20261219/ROOT_COUNT.md) describes physical counts on $R/\lambda$ sites for $1\ll R\ll\sqrt{\log(1/\lambda)}$, with [interval entropy](contrib/qubit_cluster_20261219/ROOT_PHASE.md) under the stated temperature or tilt conditions. The [first fluctuation correction](contrib/qubit_cluster_20261219/FLUCT_SPIN.md) determines the physical bulk entropy scale and selects the occupied phase on the leading attractive coexistence line. On the occupied branch the [physical ground-state entropy difference](contrib/qubit_cluster_20261219/FLUCT_DIFFERENCE.md) between $l Z/\lambda$ and $Z/\lambda$ sites has coefficient $1/3$ in $\log l$ even at zero tilt, taking $\lambda\to0$ before $l\to\infty$ with $Z=\sqrt{\log(1/\lambda)}$. At the opposite density edge a [shifted pressure law for physical qubits](contrib/qubit_cluster_20261219/SHIFT.md) holds up to the fourth-order temperature scale, including at hopping ratio one. The finite-density charge remains open.

Away from this corner no c > 1 has been found, in about 103,000 sampled qubit chains or in targeted searches, and c ≤ 1 is derived at generic points of the symmetric classes, with one time-reversal sheet still open.

On a separate [zero-field qubit line](contrib/qubit_slow_majorana_20261219/SQUARED_LOG.md), put $\lambda=\log(1/|g|)$. On intervals $1\ll\ell\ll\lambda^2$ the physical entropy has logarithmic coefficient $1/3$ at slow-exchange cancellation and $1/6$ at fixed nonzero scaled detuning. At cancellation the [positive spin gap](contrib/qubit_slow_majorana_20261219/SQUARED_LOG.md) is $O(g^2/\lambda)$. The fixed-coupling charge remains open.

With interactions on three consecutive sites, [four physical states](contrib/d4_range3_20261219/README.md) suffice for leading free $c=n/2$ for all even $n$. The [physical marker order](contrib/small_marker_order_20261219/README.md) survives at fixed couplings in the thermodynamic limit. The price is delicate and the count includes multiplicities. The [five-state version](contrib/d5_range3_20261219/README.md) keeps a separate wall letter.

An interaction on [six consecutive qubits](contrib/qubit_six_20261220/README.md) gives leading free $c_L=c_R=n/2$ for every even $n$ in ordered limits. Its [physical entropy coefficient](contrib/qubit_six_20261220/MATCHING.md) is $n/6$ on growing intervals. It simulates a neighbourhood of one five-state penalty. A [seven-site qubit interaction](contrib/qubit_seven_20261219/README.md) reproduces any five-state bond in a high-penalty limit on each fixed ring. A [different six-site interaction](contrib/qubit_seven_20261219/THIRTEEN.md) gives coefficient $13/3$ with leading free $c_L=c_R=13$. The five-qubit codewords have frozen origins.

With longer interactions, [an exact compiler](contrib/qubit_eight_20261218/README.md) implements every five- or six-state bond on qubits at range 8. The [seven- and eight-state compilers](contrib/qubit_range_shrink_20261211/gapper/README.md) use ranges 9 and 10. These preserve their parents' low spectra and infrared assumptions. [For the specific sparse bonds](contrib/qubit_sparse_limits_20261219/WALL.md), range 8 is sharp for exact invariant word encodings at six, seven and eight states. The [eight-state wall chain](contrib/qubit_tag_gap_20261219/WALL.md) and [seven-state trimer](contrib/qubit_tag_gap_20261219/SEVEN.md) have uniform gaps to the complement at range 8. Codeword positions are frozen, akin to blocking under the project's [frozen-cell convention](contrib/qubit_compiler_review_20261210/README.md). The nearest-neighbour qubit problem is unchanged.

The [November 25 quartet audit](contrib/quartet_typhon_20261125/README.md)
finds a substantial filtering bias in the historical x4≈2.05±0.2 estimate;
it is not a calibrated charge-four dimension. Operator matching and the
locking question remain unresolved (REPORT §9.219).

### Unbounded c at a fixed small d (conditional)

Any family realized at $d_0$ extends to every integer $d>d_0$ by giving the
added on-site states a finite energy cost. The extension preserves the entire
low-energy spectrum and inherits the original infrared hypotheses. [Dimension monotonicity proof](contrib/dimension_monotonicity_20261204/README.md)

**Four physical states** give [finite leading free
examples through charge six](contrib/d4_crossings_20261219/README.md).
For charges three through six the [leading velocity ratio](contrib/d4_speed_control_20261219/README.md)
can approach one. [Shorter sources](contrib/d4_speed_control_20261219/SPARSE.md)
give 15 reversible pairs at charge four and 19 at charge six,
with [all positive angles independent](contrib/d4_speed_control_20261219/INDEPENDENT.md).
The [physical circle spectrum](contrib/d4_speed_control_20261219/SPECTRUM.md)
has a common-speed limit as couplings move and the speed vanishes.
In the [reflected walk with a signed wall](contrib/d4_domain_reader_20261219/ALL_GAPS.md),
large species separation and weak read give $n/2$ disjoint
windows of leading charge one at every positive wall gap.
A separate [two-species selector](contrib/d4_long_marker_20261219/FINITE.md)
has physical period $N+6$ at fixed couplings for every
$N\ge1$. With a [signed release](contrib/d4_signed_release_20261219/PASSAGE.md),
the first data splitting gives [quantum communication](contrib/d4_signed_release_20261219/QUANTUM.md)
between tapes for every $N\ge3$. Its [interaction rank](contrib/d4_signed_release_20261219/ENDPOINT.md)
grows without bound even with nine reversible pairs.
A [different release of two carriers](contrib/d4_guard_rank_20261219/PAIR.md)
has a [full-rank response](contrib/d4_guard_rank_20261219/FULL.md)
between all $N$ bits on adjacent tapes at fourth order for every $N$.
Whether the number of gapless modes grows is open.

**Five physical states** now give a [nearest-neighbour
construction](contrib/d5_recorded_20261219/README.md) with
leading free $c_L=c_R=n/2$ at every even $n$. Two guard letters
become moving heads and bits by a double wall record their initial
species. The [explicit window](contrib/d5_recorded_20261219/CUTOFF.md)
$0<t\le 2^{-11n-20}$ selects the period $n+6$ at the data order.
Its [physical marker order](contrib/d5_recorded_20261219/ORDER.md)
persists at fixed couplings, with exponentially close copies of
low levels at the translated momenta. [Thermal and entropy
comparisons](contrib/d5_recorded_20261219/MATCHING.md) give
the leading free response, including interval entropy with
coefficient $n/6$, in moving windows. It uses many couplings
with a severe hierarchy.

**Six physical states** suffice for an unbounded leading count with
selection in finite-ring perturbation theory. A single marker species
forms triples separating $n$ data sites. For every even $n\ge2$ the
leading free charge is $n/2$. Exact examples give $c=6,8,10$ in this
free theory. The [physical entropy](contrib/d6_entropy_20261218/README.md)
has coefficient $n/6$ on growing intervals as the coupling decreases,
also after taking the thermodynamic limit first.
The [thermal coefficient](contrib/d6_pressure_20261218/README.md)
is controlled in a moving temperature window after the thermodynamic
limit. The coefficients are highly unequal and marker positions
fluctuate. The [marker Bragg peak](contrib/marker_order_20261218/RINGS.md)
survives at small fixed coupling, with a
[gap to changing the material count](contrib/marker_order_20261218/CHARGE.md).
The interacting central charge remains open.
[Six-state trimer](contrib/d6_trimer_20261218/README.md)

**Seven physical states** suffice for an unbounded leading count with
ground-sector selection at fixed couplings. A new fixed-wall chain has
$n$ Majorana crossings of each chirality for every even $n\ge2$,
giving **free** $c_L=c_R=n/2$. There are [no accidental integer
momentum relations](contrib/d7_all_even_20261218/README.md) for almost
all controls in the region and for the two examples with leading $c=7,8$.
In a [joint limit](contrib/d7_scaling_20261218/README.md) the physical
ground-state entropy on $\ell$ cells is $(n/6+o(1))\log\ell$ for
$\ell\to\infty$ with $\ell/J+\ell t^2\to0$. The weak coefficients
are extremely small. At fixed coupling the [torus partition function](contrib/d7_torus_20261219/ACTION.md)
reduces exactly within a selected mask to weakly interacting
fermions with pairing. Their [infrared spectrum](contrib/d7_torus_20261219/INFRARED.md)
and interacting central charge remain open.
[Seven-state Majorana construction](contrib/d7_majorana_20261218/README.md)

**Eight physical states** also suffice for an unbounded number of
nonresonant leading modes in the selected ground sector of a uniform
nearest-neighbour chain. For $n$ interior bits, the number $F_n$ of
right-movers (and of left-movers) obeys $\liminf F_n/n\ge0.47807245\ldots$.
All unordered momentum-pair sums are distinct. At each fixed $n$, one
can fix the microscopic couplings before taking the ring large, and the
ground space selects the required periodic wall spacing. An explicit
40-bit example with equal ordinary and express walks has at least 16
leading modes. In a [simultaneous weak-coupling limit](contrib/d8_scaling_20261218/README.md),
the physical entropy on $\ell$ cells is $(F_n/3+o(1))\log\ell$ for
$\ell\to\infty$, $\ell/J\to0$ and $\ell t^2\to0$, where $J$ counts cells.
The full spectrum at bounded scaled energy also approaches the free
spin spectrum with the translation multiplicity when $Jt^2\to0$.
Controlling the interacting infrared theory at fixed
couplings remains the step to an unbounded microscopic Virasoro $c$.
[All-size band proof](contrib/d8_arbitrary_chirality_20261207/analytic.md) ·
[Ground-sector theorem](contrib/d8_uniform_walls_20261207/README.md) ·
[December 7 results and finite examples](contrib/small_d_campaign_20261207/README.md)

The examples below are explicit cell constructions. Gapped cells of length n carry logical particles whose band has 2n simple Fermi points, so the predicted infrared theory has c growing with n while d stays fixed. In each case the finite band data are certified. The step from the microscopic chain to the multicomponent Luttinger liquid rests on the same stated infrared inputs, namely matching to the logical model, selection of the right ground sector, and Gaussian RG stability.

| d | Predicted c | Certified | Where |
|---|---|---|---|
| 9 (frozen cells) | n | Band data and fixed-coupling selection of the $n+1$ translated origins at $n=9,10,11,12,14,16,20$. A modified bond has an all-size band proof, volume-independent local bounds and exact ground-sector selection on compatible rings. | [Original frozen-bond proof](contrib/unbounded_c_translation_review_20261207/FROZEN_NINE.md), [all-size modified bond](contrib/markerless_all_n_20261118/README.md), [uniform bounds](contrib/markerless_uniform_matching_20261118/README.md) |
| 10 (one mobile vacancy) | n + 1 | Same n as d = 9, plus finite mobile sector comparisons. The mobile selector and its J/t budget are open. | [markerless_d9_d10](contrib/markerless_d9_d10/README.md), [mobile control](contrib/markerless_mobile_control_20261118/README.md) |
| 11 (frozen) and 13 (mobile) | 11 and 14 | Members n = 11 and n = 13. d = 13 was red-teamed. | [small_d_note](contrib/small_d_note/note.pdf) |
| 4464 | n + 1 | Every n. Massive matching, ensemble transfer and c from a Gaussian limit are proved and refereed. The open core is a constructive RG. | [expert note](contrib/expert_note/note.pdf), [referee](contrib/referee_C44_C45/README.md) |

Numerics on the logical vacancy model give c = 2.0, 2.9 ± 0.1 and 3.98 ± 0.05 at n = 1, 2, 3, and the projected d = 4464 chain gives c = 3.00 ± 0.02 at n = 2. Intermediate versions (a d = 12 mobile proposal, d = 20 and 22 all-n families, a d = 24 one-vacancy chain) are kept in `contrib/` and described in UPDATES.md.

At physical **d=7**, the original bond has five nonresonant leading modes
at six, seven and eight bits. One additional diagonal nearest-neighbour
projector gives **six** at both six and seven bits, with 12 simple
crossings and 78 distinct momentum-pair sums in each case. The simpler
real five-mode member has a pair-transfer instability at one loop.
[One-projector certificates](contrib/d7_readout_growth_20261207/README.md) ·
[Eight-bit original bond](contrib/d7_eight_bit_20261207/INTERFACE.md) ·
[Interaction calculation](contrib/d7_cooper_flow_20261207/README.md)

A separate analytic construction gives exactly two
nonresonant leading modes for every n≥3. Independent checks include the
full two-cell Fock space through n=4. A three-mode finite member has a
ratio below 1.65 among its six weak real coefficients, with a separate
hierarchy between those coefficients and the walks. For a sufficiently
small nonzero port the original bond selects the intended cell length on
compatible rings even with zero illegal-pair penalty. The December 3 audit
reproduced the five-mode examples and found that the proposed independent-dimer
approximation loses all ten crossings. [Seven-bit retuning](contrib/d7_seven_bit_retuning_20261203/README.md) · [Seven-state results](contrib/d7_campaign_20261129/README.md) · [Obstruction audit](contrib/d7_obstruction_audit_20261203/README.md)

A different **seven-state** bond uses a run of three copies of one
marker to send carriers to opposite ends of a cell. For every $n$, one
additional imaginary data exchange equal in strength to the data
field gives exactly $n$ simple Fermi pairs. For almost every small
field at suitable fixed rail controls, every nonzero number-conserving
momentum transfer is nonresonant in this leading band.
A finite example gives 32 channels at $D=1089$. At sufficiently small
fixed coupling the marker pattern has Bragg order with period
$n+3$ and the low spectra repeat in momentum up to exponentially
small errors. The interacting value of $c$ remains open.
[Equal-strength theorem](contrib/d7_equal_trimer_20261219/README.md) ·
[32-channel example](contrib/d7_trimer_translation_20261207/SIMPLE_BAND.md) ·
[Fixed-coupling marker theorem](contrib/d7_trimer_order_20261219/ORDER.md)

Frozen cells can break physical translation and provide many orbitals
inside each vacuum. In the mobile constructions the same periodicity
can live in the ordered sequence of occupied sites while the physical
markers fluctuate. An exactly solvable fixed-$d=8$ nearest-neighbour
comparison has arbitrarily long spontaneous periods and $c=1$ in every
vacuum. [Comparison of the mechanisms](contrib/unbounded_c_translation_review_20261207/README.md)

### Growing d with c/d → ∞ (conditional)

A sparse species-graph family has predicted c = (p+1)(p²+p+1) + 1 at d = O(p² log p), so c/d diverges. The finite pieces (ports, reversible circuit, controller, initialized core) are constructed explicitly, and the conformal conclusion uses standard massive-sector integration and Gaussian RG. See [the candidate argument](contrib/research_continuation/PROPOSED_COUNTEREXAMPLE.md) and [its infrared audit](contrib/research_continuation/IR_AUDIT.md).

### Proofs, and a replacement bound

c ≤ d − 1 is proved for quasi-free chains (c ≤ log₂ d), SU(d)-symmetric bonds, and some classes of infrared theories. At d = 2 it is proved in the symmetric ferromagnetic rank-one class (c ≤ 1/2) and in the outer regions of the one remaining staggered-field family ([proofs](contrib/d2_gap_reduction/README.md)).

Since the cell constructions suggest that c alone is not bounded at fixed d, we also propose a bound with the velocities left in, A = Σ_a c_a v_a ≤ π M log₂ d, with M the gauge-optimized bond half-spread. It holds in every solvable family and is proved for quasi-free chains (A ≤ 2M, sharp), free-fermion and classical chains, and WZW sectors coupled to on-site symmetries. The general case reduces to showing C(d) = sup_L L(E_{2L} − 2E_L)/M is finite.

- At d = 2, C(2) is finite on the whole U(1) class (XXZ plus DM along z plus field), with an explicit constant of 6.91 on −1 < J_z/J ≤ −1/√2 next to the ferromagnet (REPORT §9.207, §9.210).
- At general d, (L e₀ − E_L)/M → 0 uniformly over all bonds, but with no rate at reachable sizes. A ≤ 2M holds for two-species exchange chains, and a crossover-free bound holds for the critical ferromagnetic Potts chains at Q = 3, 4 (REPORT §9.207).
- For the cell constructions above, the sum of Fermi speeds is at most C d⁴ times the bond norm, so free cells cannot make A unbounded. With interactions this is not controlled (REPORT §9.210, §9.211).

A finite C(d) for general chains is open.

### Other small d

At d = 3 to 7 nothing above d − 1 has been found in symmetric families. If the qubit c = 2 is confirmed, two on-site copies give c = 4 at d = 4, and a vacancy lift targets c = 3 at d = 3 ([note](contrib/small_d_lifting_20261116/README.md)).

## Open problems

These were written when the main line was a proof, and they are still open. For the tasks that matter most for the construction, see STATUS.md.

1. Find a locality-based budget for neutral sectors: starting from a fixed two-site bond on ℂ^d ⊗ ℂ^d, bound all emergent stress-tensor sectors by d − 1.
2. Find an improvement-independent version of the velocity-free stress response F_h(q) = ∫ S_h(q,ω)/ω² dω → C|q|/(24π), and a microscopic bound on it. A [site-centred response](contrib/centred_stress_20261219/README.md) is invariant under bond redistributions, with the charge formula and bound proved in the nearest-neighbour quadratic Majorana class under its spectral assumptions.
3. Prove a nearest-neighbour level ceiling k ≤ ind(R) for chains with an on-site symmetry flowing to WZW models, or find a chain that violates it (for example Sp(4)₂ on ℂ⁴, or SO(N)₃ on an SO(N) vector).
4. Run larger sizes on the two numerical loose ends: qubit chains with entropy slopes 1.35 to 1.7, and small-angle Sp(4) (REPORT.md §7).
5. Establish Bethe-ansatz completeness for fundamental gl(d) chains, with control of massless strings. That would give c ≤ d − 1 for this integrable class.

## Layout

| Path | Contents |
|---|---|
| `STATUS.md` | The current state on one page; start here |
| `REPORT.md` | The running report, with every claim tagged and provenance in §6 |
| `UPDATES.md` | Dated announcements of each research round, newest first |
| `lit.md` | Literature map, claims tagged [read] or [recalled] |
| `routes_draft.md` | Short derivations behind REPORT.md §3 |
| `specs/` | Self-contained problem statements given to the model runs (`_background.md` is shared) |
| `codex/*.out` | The answers those runs returned |
| `codex/work_*/` | Code, data and full write-ups of each run |
| `codex/opus_check_C3/` | Independent check scripts |
| `contrib/` | New results from collaborators, one folder each |
| `tools/` | Literature digests of techniques that might apply (entanglement bootstrap, McGreevy's notes) |

## Provenance

The material up to October 2026 was produced with AI assistance and has not been refereed. Claude (Anthropic, Opus 5.5) planned the work, wrote REPORT.md and checked results, so "I" in REPORT.md refers to Claude. Closed-book derivations and numerics were run on GPT through the Codex CLI, almost all on gpt-6-astra. Two early runs on gpt-5.6-sol are kept for comparison. Contributions should say in the same way who or what produced them.
