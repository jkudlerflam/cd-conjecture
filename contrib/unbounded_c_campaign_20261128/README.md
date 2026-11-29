# Fixed dimension unbounded central charge campaign

2026-11-28. **[Research overview and authorized deployment; no new
microscopic CFT theorem.]** The user requested up to five new chats,
each managing collaborating agents that check one another's work,
with IAS numerical access, regular GitHub synchronization, and synthesis
in the originating chat. The current priority is smaller microscopic d
and stronger support for the existing constructions.

The [first monitored results](FIRST_RESULTS.md) include a new finite
seven-state leading-band seed, independently checked restrictions on
minimality arguments, sharper d=9 interaction bounds, and completed
IAS calibration/response pilots. These do not yet establish a smaller-d
unbounded-c family or a microscopic CFT theorem.

## Current overview

The target is a family of Hermitian, one-site translation-invariant,
nearest-neighbour bonds h_n on C^d tensor C^d, with one fixed physical d.
For each n, couplings are fixed before taking chain length L to infinity.
The desired unitary compact infrared theories have c_n growing without
bound. The project allows multiple sectors with finite positive, possibly
unequal velocities, reporting their total nonchiral Virasoro c. A common
spacetime velocity is a separate property. Do not count ordered vacua,
markers, blocked degrees of freedom or transient entropy as extra c.

**The developed pre-campaign small-d candidates were d=9 frozen and d=10
mobile. The modified d=9 model remains the smallest alphabet here with
an arbitrary-n leading-band proof. This campaign has added explicit d=7
finite leading seeds at n=2 and n=3, with arbitrary-n growth still open.
None is proved minimal or has a complete microscopic unbounded-c theorem.**
The user's phrase “d=1 or 10” is interpreted as “d=9 or 10.” Literally,
d=1 gives a one-dimensional many-body Hilbert space and only scalar
Hamiltonians, so it has no nontrivial critical bulk or positive c.

The nearest-neighbour restriction is essential. If interaction range is
allowed to grow with the family index, spin-1/2 cluster models already
realize so(N)_1 with c=N/2. Their string terms act on a growing number
of adjacent spins, so they do not answer the fixed-range nearest-neighbour
question. This is an established alternative mechanism and a useful
control, not a smaller-d solution within our target class.
[Primary paper, equations 1–4](https://arxiv.org/html/1504.07044v3).
The original nearest-neighbour question is stated by
[Latorre and Sierra](https://arxiv.org/abs/2403.17242).

### Mechanism and evidence ladder

| Construction | Mechanism and intended c | Established ingredients | Remaining issue |
|---|---|---|---|
| New d=7 finite seeds | Single rail with physical data swaps and fields; leading n=2,3 modes | Independent exact nonresonant root certificates, full-Fock matching, zero-port selection | Arbitrary-n growth, nonzero-port selection and microscopic interacting IR; phase hierarchy remains |
| Original frozen d=9 | A selected cell of n+1 sites holds n payload bits; virtual carriers generate n gapless fermion bands, predicting c=n | Exact legal-sector invariance; literal cluster checks; logical band certificates at n=9,10,11,12,14,16,20 | Original schedule is not proved for every n; microscopic interacting IR matching remains conditional |
| Modified frozen d=9 | Biased vacuum clock and L1 readout give an arbitrary-n leading-band family | All-n simple roots and distinct pair sums; local fourth-order interaction bounds; exact nonzero-port ground-sector selection on compatible rings | All-scale interacting matching, dressed momentum margins and CFT identification; incompatible sizes require care |
| Original mobile d=10 | Add one transparent vacancy to the original nine-state alphabet; predict n payload modes plus one density mode, c=n+1 | Corrected contact-weighted bond; finite sector certificates; a uniform canonical contact-response channel | Full thermodynamic mobile selection and finite-J/t matching; higher response channels and remainders |
| Earlier d=11/13 and d=20/22, d=4464 | Marker/clock variants and mobile wrappers of the same broad cell mechanism | Different combinations of finite certificates, all-n band arguments and wrapper estimates | Do not transfer one variant's hypotheses to another; larger d is not the current priority |

Sources: [original 9/10](../markerless_d9_d10/README.md),
[modified all-n 9](../markerless_all_n_20261118/README.md),
[uniform frozen matching and selection](../markerless_uniform_matching_20261118/README.md),
[mobile finite certificates](../markerless_mobile_control_20261118/README.md),
[mobile response](../markerless_thermodynamic_selector_20261118/README.md),
[historical 20/22 construction](../smaller_d_unbounded_20261116/README.md),
and the [project overview](../../STATUS.md).

The nine-state alphabet is four data orientations L0,L1,R0,R1; one
vacuum head W; two active tokens A,B; and two express tokens XA,XB.
Removing markers and vacancy colours produced the 9/10 reduction.
The express path changes how virtual propagation couples payloads and
avoids the simple reflection/dimerization obstruction of the tested
seven-state deletion. That obstruction is specific to its rules. A
different single-rail nine-state seed has a two-flavour perturbatively
stable resonant example and a failed tested three-flavour extension;
it neither establishes arbitrary c nor rules out every resonant design.

Longer cells can store more modes without adding states at each site.
The price in current proofs is severe coefficient hierarchy and shrinking
low-energy scales. Compactness of normalized bond space alone cannot
bound c: a sequence can approach a singular bond where velocities vanish
or crossover lengths diverge. A velocity-weighted bound is also not a
central-charge bound without an appropriate velocity lower bound.
The earlier numerical “velocity ladder” was corrected in REPORT §9.211:
congruence eigenvalues are not physical velocities. See the
[compactness analysis](../smaller_d_unbounded_20261116/COMPACTNESS.md).

Numerical evidence must be labelled by level: literal microscopic chain;
an exactly invariant sector of it; a finite-order effective Hamiltonian;
or a free logical band. The existing c approximately 2,3,4 results for
logical vacancy models support the broad mechanism but are not direct
measurements of the nine- or ten-state microscopic family. A finite list
of members cannot establish unboundedness. Small-n microscopic tests,
uniform error estimates and an arbitrary-n argument complement one another.

## Five assignments

| Team | Owned directory | First discriminating task |
|---|---|---|
| A: smaller physical alphabet | `contrib/unbounded_smaller_d_20261128/` | Construct and audit a literal d<=8 bond, or a precise obstruction to a specified compression; test legal sectors and the first multi-mode symbol before pursuing an all-n transfer |
| B: mechanisms and minimality | `contrib/unbounded_minimality_20261128/` | Audit alternate routes and prove the strongest correctly scoped obstruction; distinguish d=1, fixed-range free theories, exact-marker architectures and arbitrary interacting bonds; independently challenge Team A's strongest candidate |
| C: modified d=9 infrared matching | `contrib/unbounded_d9_ir_20261128/` | Identify and control the most dangerous actually generated interaction and its momentum/velocity budget beyond leading bands; supply a quantitative finite-coupling target to Team D |
| D: d=9 numerical validation | `contrib/unbounded_d9_numerics_20261128/` | Run calibrated IAS comparisons of literal finite-coupling clusters and the effective model, then seek a small-n many-cell scaling window with resolvable modes and tested sector selection |
| E: d=10 mobile validation | `contrib/unbounded_d10_numerics_20261128/` | Extend local/nonzero-q contact response and bulk-subtracted defect comparisons for the corrected original mobile model, beginning with N=10 reproduction and an N=12 half-occupancy pilot if feasible |

Team A should consider sharing states, directional/chiral alternatives,
resonant but RG-stable designs and alternative encodings; a failed
strict pair-sum test is not itself a no-go. Team B should include the
known growing-range qubit examples and determine exactly which hypothesis
their conversion to NN would cost. A universal d>=9 claim requires
excluding every d=2,...,8 mechanism, not just the existing alphabet.

Team C must keep the modified model distinct from the original mobile
one. Team D must use orthonormal physical code states, resolve numerical
cancellation with justified precision, retain interactions and compare
different sizes at fixed coefficients. Moderate-hierarchy diagnostic
points must not inherit certificates for a different schedule. Team E
must retain quantum clocks and connected defect backgrounds; saturation
of a few response values is not a uniform bound or an unbounded-c theorem.

## Required team workflow

Each new chat is a manager and must actually launch three collaborating
subagents: two complementary researchers and one dedicated independent
auditor. Use the user's standing GPT-6 Astra Max preference for manager
and workers (`gpt-6-astra`, reasoning `max`); use `fork_turns=none` when
specifying worker model overrides. Record actual IDs and model settings.
Do not silently substitute models or create further user-facing chats.
If slots are temporarily unavailable, queue work and document the limit.

The manager assigns follow-ups, passes concrete formulas/data between
researchers and auditor, and resolves or records disagreements. Each
auditor must independently derive or reproduce a decisive claim, not
just proofread. Workers own disjoint subfolders. Only the manager handles
Git mutations and cluster submissions for its team. No independent human
review is implied by agent auditing.

Each team maintains README.md, PROGRESS.md, CLAIMS.md, INTERFACE.md and,
for calculations, RUNS.md. INTERFACE.md contains compact reusable inputs,
hypotheses, artifacts and requests for the other teams; the coordinator
relays these and pairs A/B and C/D for cross-checks. Record failed routes
with their actual scope. Prefer simple bonds and robust parameter regions;
report independent real controls and literal monomials separately after
removing constants, telescoping terms and a positive common energy scale.

Deliver a substantive first audited checkpoint, publish it, and identify
the next calculation. Do not equate a literature summary or a speculative
plan with completed research. Numerical teams should execute validated
pilots and justified follow-ups, not merely write submission recipes.
The coordinator monitors compact snapshots and the shared files and
reports meaningful findings to the user in the originating chat.

## Cluster and publication coordination

The user explicitly authorizes IAS numerical work for this campaign.
Use `python3 tools/typhon/typhon.py` and the
[runbook](../../tools/typhon/README.md), listing all actual sources and
inputs in each fresh job recipe. Use `uc28-a` through `uc28-e` run-name
prefixes. Start with correctness and timing pilots; at most one substantial
job per team initially. Defaults are 1 CPU, 2 GB and five minutes. Adjust
from measured needs; initial production caps are 8 CPUs, 64 GB and
12 hours per job, with checkpointing and numerical stopping criteria.
These caps are not runtime estimates. Check live allocations and avoid
duplicating runs. Larger jobs require a concrete measured justification,
not a blind exponential-size sweep. The queue was empty at initial inspection.

Do not run sustained many-body calculations on the Mac. Verify allocation
state, exit code, residuals and convergence after fetching. Preserve large
checkpoints remotely outside fetched results. Small source snapshots,
raw observables, precision diagnostics and convergence tables belong on
GitHub. Every reported central-charge estimate needs controls, size/chi
checks and its physical/effective-model scope.

The common checkout is main. Synchronize at meaningful checkpoints and
roughly every 30 minutes: stage only owned files, commit, pull with rebase,
push, and verify upstream agreement. Coordinate all Git mutations using
the atomic directory `/tmp/cd-conjecture-git-sync.lock` and an owner.txt
with unique ownership. Never remove another owner's lock or silently
stash/discard another chat's edits. If active foreign edits prevent a
safe rebase, fetch and finish integration at the next safe checkpoint.

The originating coordinator exclusively owns this campaign directory,
registry and shared README/STATUS/REPORT/UPDATES summaries. Teams provide
SHARED_SUMMARY.md within their owned folders; the coordinator integrates
them, satisfying CONTRIBUTING without five simultaneous root-file edits.
All managers must push their findings before concluding and explicitly
report anything still uncommitted, unpushed or numerically running.

## Deployment status

Prepared against main `c012f7c5` on November 28. Chat identifiers and
observed completion are recorded in REGISTRY.json. All five initial
assignments and the selected follow-ups have completed; all campaign
cluster jobs have finished. Results are in FIRST_RESULTS.md. Initial
overview: OpenAI Codex, GPT-6 family, with repository review and the
primary papers linked above. This deployment creates no new theorem.
