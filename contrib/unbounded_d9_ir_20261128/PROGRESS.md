# Team C progress and audit log

Initial-checkpoint times below are UTC on 2026-11-28; the follow-up is
explicitly dated November 29 UTC. Physical target: the modified
microscopic d=9 nearest-neighbour family at fixed coefficients before the
thermodynamic limit. No microscopic CFT conclusion is asserted.

## Actual deployment

Manager chat: `01a22488-87d2-7fc2-a5c7-c798d075bacb`, host `local`.
Campaign dispatch requests `gpt-6-astra`, reasoning `max`; the in-chat
metadata does not independently expose the manager's runtime model.
The three successful worker calls explicitly selected `gpt-6-astra`,
reasoning `max`, with `fork_turns="none"`; no model substitution was made.
The collaboration tool exposes canonical IDs, recorded verbatim below.

| Canonical worker ID | Role | Owned folder | Launch settings |
|---|---|---|---|
| `/root/channels` | Symmetry, generated quartic projection, momentum channels | `channels/` | `gpt-6-astra`, `max`, fresh context |
| `/root/matching` | Physical velocities, finite-coupling budget, small-n targets | `matching/` | `gpt-6-astra`, `max`, fresh context |
| `/root/auditor` | Independent derivation and reproduction | `auditor/` | `gpt-6-astra`, `max`, fresh context |

Only the manager performs Git mutations or submits IAS jobs. Workers have
instructions to communicate directly and own disjoint subfolders.
No independent human review is implied by their audits.

## Checkpoints

- 23:39–23:43: Read AGENTS.md, CONTRIBUTING.md, the full shared campaign
  specification and the prior all-n and uniform-matching sources. Started
  on main at `1bb70a65`. Initial pull encountered sandbox protection, then
  foreign active edits; no edits were stashed or discarded. Fetched under
  the common atomic Git lock. After the coordinator committed, completed
  `git pull --rebase`; main was current at `7a7bcf0a`.
- 23:43: All three workers verified running with `list_agents`. Researchers
  agreed on a common n=2 diagnostic at q=.21, w=.4, D=2, t_d=.08, retaining
  the literal fourth-conversion tensor. Researcher 2 will select a field
  with four simple roots and give orthonormal physical Fermi vectors.
- 23:44: Manager supplied an improved finite Gaussian covariance lemma to
  all workers. Auditor independently checked the Riccati identity and the
  sharp relative-matrix bound, and is reproducing numerical examples.
  The bound removes the previous velocity-condition-number loss; it does
  not prove exact integration of residual auxiliary couplings or all-scale RG.
- 23:44: Researcher 1 supplied the antisymmetrized chiral projection of the
  actually generated attractive readout interaction. The auditor will
  independently check normalization and the clock susceptibility.

- By 23:46: Researchers found that the old D=2, t_d=.08 coefficient point
  does not furnish four roots. The agreed replacement is n=2, q=.21,
  w=.4, D=8, t_d=.000015625, epsilon=1e-8, with four roots and numerical
  delta4=.0012867513. INTERFACE.md now records the alternative explicitly.
- By 23:46: Researcher 1 and auditor independently derived a new all-n local
  bound on readout-induced endpoint visibility. Their stronger finite-field
  statement avoids inverse tiny endpoint amplitudes. They are cross-checking
  separate left/right endpoint factors for different neighbouring bit words.
- By 23:46: Auditor checked the static root-displacement lemma, requiring
  epsilon0<Delta/2 to preserve band isolation. This requirement is retained
  in MOMENTUM_BUDGET.md. The lemma remains conditional on actual matched
  self-energy bounds and makes no all-scale claim.
- By 23:50: Channels and auditor completed the all-n finite-field endpoint
  proof and complete mixed fourth-order bound. The manager independently
  checked the four term estimates. At n=2,q=.21 the bound improves 43.7-fold.
  Literal K24 projection identifies a nonzero near-resonant conversion
  quartet; the auditor reconstructs the readout tensor using independent CAR
  matrices and physical carrier inverses.
- By 23:54: Both researchers and auditor reproduced Team D's distinct
  q=.5,w=.8,D=1,Delta=.5 finite-g diagnostic. Corrected a preliminary
  doubled one-cell field before publication. Three independent projections
  agree on the .0344032 forward norm and .1075775 actual marginal quartet
  margin. Auditor verifies the filled-sea Wick contraction with exact Fock
  traces; its matrix error is below 2e-24. No selector theorem is transferred.
- By 23:55: Matching supplied g=1e-4 for the D=8 finite-order four-root
  diagnostic after the g=.13 vacuum quadratic failed. It also computed a
  fixed-coefficient full local budget at g=2^-50,lambda=2^-232. Manager QA
  caught insufficient D=8 Hartree-Fock quadrature convergence; the worker
  is resolving it before final quantitative use. Team D's separate
  Hartree-Fock quadrature already converges to 2.57e-15.

## Publication checks

No Team C IAS job was needed or launched: the calculations are bounded
clock/carrier/2448-state coefficient solves lasting fractions of a second.
All three workers completed and froze their artifacts. By 23:56 the D8
quadrature issue was corrected using panels near narrow avoided crossings;
final differences are 1.92e-15 (D8) and 1.27e-15 (Team D). The manager reran
all six reproduction scripts in dependency order, with all exit codes 0,
then checked Python syntax and local links. RUNS.md and verification.json
record versions, hashes, convergence limits and process times. Only owned
files will be committed under the shared atomic Git lock. Global IR
matching remains open.

The complete audited checkpoint was committed and pushed as `9afdb030`
(`Bound d9 readout distortion and audit physical interaction channels`).
The shared checkout contained other teams' active edits, so the routine
pull with rebase was blocked by those edits. Under the owned atomic lock
the manager fetched, verified origin/main was an ancestor, pushed without
rewriting history, and verified HEAD versus origin/main as 0 ahead/0 behind.
No foreign edit was staged, stashed, discarded or committed. All Team C
files were clean after the push; no Team C numerical job remains active.

## Focused three-cell follow-up

At 2026-11-29 00:00 UTC (November 28 evening in America/New_York), the
coordinator requested one bounded follow-up on Team D's exact M3 result.
The manager inspected D's INTERFACE/RUNS, design and postprocessor, then
reactivated the same three canonical workers with their existing model
settings. Channels derives the connected K4 and return-word structure;
matching independently postprocesses raw polar matrices and uncertainty;
auditor independently checks winding, normalization and a decisive result.
No extra agent or user-facing chat was created. The shared checkout was
inspected and routine synchronization attempted under the common lock.

Matching located the fetched completed M3 results under
`runs/typhon/uc28-d-m3-20261129t0000/`, job 17797377. Team C will use these
inputs and avoid duplicating D's microscopic cluster job. The requested
observable, physical normalization, fixed parameters and short-ring
exceptions are now published in the owned INTERFACE.md working copy.

- 00:02–00:05 UTC November 29: Channels derived the complete connected
  fourth-order coefficient from pair A/B matrices. Auditor independently
  derived it and the exact clock identity r=-Tr(Rv), giving the improved
  O(n zeta^2) full-operator bound. All workers communicated the formulas,
  field-square multiplicity correction and triangle return-word proof.
- By 00:06: Matching rejected the initial M3 polar matrices after detecting
  missing polishing records and Gram defects up to 5.34e-4. Team D was
  already running a same-parameter QR/Rayleigh-Ritz rerun; Team C submitted
  no duplicate job. Earlier provisional comparisons were superseded.
- By 00:10: Accepted polished job 17797422 was fetched by Team D and verified
  by C's matching worker and auditor as COMPLETED 0:0. The complete K4
  reduces the observed full 64-state errors to 5.93e-14 and 1.03e-15, below
  the diagnostic floors. Exact n1 literal controls and independent n2
  pair-factor assembly reproduce the entire fourth-order matrix.
- By 00:12: Manager's finite-M3 isolation proof uses an exact rational LDL
  certificate; auditor independently checks all leading Sylvester minors
  with integer Bareiss elimination. The finite zero-port even-sector gap
  is at least 3/5, and the code remains isolated at lambda=.1/.05. This is
  explicitly not a thermodynamic or tiling-selection statement.
- Workers then froze their follow-up artifacts. The next recommended
  calculation is complete fixed-n2 sixth order with cycle terms and a
  demonstrated precision budget. No Team C IAS job is active or was added.
- 00:14 UTC: The manager reran all five follow-up scripts and the rejected-
  input guard. All positive checks passed and the unpolished input was
  rejected as required. Source/output hashes, versions and runtimes are
  preserved in verification_followup.json. Python syntax and local document
  links passed. The bounded follow-up is frozen for publication; sixth
  order remains a recommendation, with no additional calculation started.

The completed follow-up was committed and pushed as `94b256e5`
(`Derive and audit complete d9 three-cell fourth order`). With the shared
checkout otherwise clean, pull with rebase succeeded; the push was
fast-forward and HEAD versus upstream was verified as 0 ahead/0 behind.
The manager held and released only its owned atomic synchronization lock.
No Team C job remains active and no further calculation was launched.
