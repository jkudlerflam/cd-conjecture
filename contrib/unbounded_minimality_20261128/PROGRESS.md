# Team B progress and provenance

All timestamps below are UTC; the user-facing campaign date is November 28, 2026
(America/New_York). Work is on shared `main`.

## Actual group

| Role | Actual identifier returned by tool / registry | Model and reasoning | Owned files |
| --- | --- | --- | --- |
| Manager | chat `01a22488-7cec-7f02-8f79-0452124a9efc`, agent `/root` | Dispatched with user-requested `gpt-6-astra`, `max`; metadata reader does not expose an additional backend-model field | This directory's top-level files |
| Restricted-obstruction researcher | `/root/restricted_obstructions` | Spawn accepted with `model=gpt-6-astra`, `reasoning_effort=max`, `fork_turns=none` | `restricted/` |
| Alternate-route researcher | `/root/alternate_routes` | Spawn accepted with `model=gpt-6-astra`, `reasoning_effort=max`, `fork_turns=none` | `alternatives/` |
| Independent auditor | `/root/independent_audit` | Spawn accepted with `model=gpt-6-astra`, `reasoning_effort=max`, `fork_turns=none` | `audit/` |

All three workers were actually launched, not merely proposed. No model
substitution was requested. All have peer identifiers and instructions to
communicate formulas and counterexamples directly. Only the manager mutates
Git or submits IAS jobs. No further user-facing chat was created.

## Log

- 2026-11-28 23:41: read AGENTS.md, CONTRIBUTING.md, the complete campaign
  specification and the initial repository state (clean `main`). Began the
  required compactness, eleven-state, seven-state and modified-nine-state audit.
- Between 23:41 and 23:44: launched the three workers above. Independent auditor's
  assignment: derive the quadratic Laurent-root bound and blocking cost from
  scratch; challenge sector, range, physical-d and infrared quantifiers.
- During startup: synchronization encountered the coordinator-owned atomic lock.
  Left the lock and repository untouched; continued read-only research.
- By 23:44: after coordinator released the lock, acquired our own
  unique lock, ran `git pull --rebase` on clean `main` (already up to date),
  and released only our lock. Shared deployment checkpoint is `7a7bcf0a`.
- First researcher exchange: proposed microscopic quadratic bound `c <= q R`
  for q complex orbitals and range R; auditor must handle BdG redundancy,
  conical crossings and chiral tilt explicitly. Alternate researcher is
  deriving the exact cost `b >= A-1`, `d=2^b` for uniform contiguous blocking
  of the A-site cluster string. These are pending checks, not global no-gos.
- Manager follow-up: investigate the stronger rank-one stationary-marker
  separator lemma (NN bonds factorize between bounded cells), in addition to
  the exact d=2 diagonal-marker observation. Shared with researcher 1.
- By 23:46: researcher 1 and auditor independently derived the exact
  reflection-block rank theorem; researcher 2 found an open-interval scalar-
  field counterexample, independently verified by the auditor. The auditor
  also confirmed rank-one separator and normalized XX velocity-collapse
  statements. INTERFACE.md now contains concrete reusable formulas and scope.
- Cross-team follow-up: read Team A's published d8 rules and exact d7 n=2
  seed; assigned its clock/profile, determinant and general-n controllability
  checks to our researchers. No all-n or CFT status is transferred.
- 23:51–23:52: first substantive checkpoint committed and pushed as
  `19335b93`; `HEAD` and `origin/main` matched, counts `0 0`. Foreign tracked
  edits were preserved; the checkpoint fetched rather than attempting a
  rebase over those edits. The startup clean-tree pull had already succeeded.
- 23:52: independent d7 cross-checks succeeded: exact T via the auditor's
  Cayley-Hamilton reconstruction, n=2 control projections, and chiral
  four-root/all-pair certificates with conservative chord bounds >1/5 and
  >1/4 from separate methods. These concern the leading finite symbol only.
- Coordinator follow-up: continue to the actual general-n controls and n3
  test. Derived the weighted tridiagonal M family and its matched-swap spin-one
  specialization at n3; assigned complementary structural and counterexample
  searches, with an independent audit. A control-space dimension count is
  explicitly not treated as a root-count obstruction.
- 23:57–23:59: Team A supplied its positive n3 point. Researchers independently
  verified physical membership and source/gauge CAR identities; the auditor's
  different path-four polynomial inverse and interval method certified all
  six roots and 21 pair sums. Stopped the bounded unsuccessful probe rather
  than treating it as an obstruction. Equal-real-carrier leading onsite
  cancellation was independently derived by manager, researcher 2 and auditor.
- 2026-11-29 00:03 UTC (still November 28 locally): manager reran the n3
  certificate, exact physical/CAR reconstruction, membership/velocity check
  and the separately audited narrow centered-root lemma. All passed. The
  auditor also independently reproduced a conservative sufficient quadratic
  perturbation radius of 9.613649885e-12.
- All three workers delivered final stable files. No n4 search was launched;
  no Team B IAS job or unattended calculation remains. The first checkpoint
  already meets the requested audited-result objective; the final publication
  adds the coordinator-requested n3 cross-audit and complete provenance.

## Resource state

No IAS jobs submitted or running for Team B. Heavy numerics have not been
run on the Mac. The first intended checkpoint is analytic, with small exact
algebraic checks only.
