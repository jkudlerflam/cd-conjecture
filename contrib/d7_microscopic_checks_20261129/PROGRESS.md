# Research record

All timestamps are UTC on 2026-11-29. The manager controls Git and IAS
jobs. The five campaign chats share one checkout on main. Baseline
`0ecf4303` was current after the initial locked rebase.

| UTC | Actual task ID | Assignment or result |
|---|---|---|
| 14:18 | Manager chat `01a22488-9e2a-7c71-8de5-5277844d3678` | Dispatched with GPT-6.2 Astra, Max. Check physical energy and perturbative units, coordinate independent implementations and sector audit. |
| 14:18–14:19 | `/root/d7_literal` | Fresh researcher in `literal/`. Enumerate physical words, all six projected controls and two-cell Fock operators, including four flavours. |
| 14:18–14:19 | `/root/d7_finite` | Fresh researcher in `finite/`. Exact nonzero conversion in the second-order port coefficient, nonquadratic norms and momentum sensitivity. |
| 14:18–14:19 | `/root/d7_audit` | Fresh independent auditor in `auditor/`. Grid recurrence for the hopping, independent single-cell spectral products at finite conversion, sector proof review. |
| 14:21 | Three workers | The literal researcher exchanged the projected profiles and normalization with the other two workers. The two finite-conversion implementations will compare at g=0.001 and 0.01. |
| 14:22 | Manager | Submitted IAS pilot `17809523` to reproduce the published three-flavour coefficients and calculate the four-flavour coefficients from the physical bond. |

Each November 29 worker launch explicitly requested `model=gpt-6.2-astra`,
`reasoning_effort=max`, `fork_turns=none`. The launch responses returned
the three distinct task IDs above without an availability error.

14:23 UTC. Pilot 17809523 completed successfully. The independent
rational and physical four-flavour hopping agree within 2.09e−17 per
entry. Team A supplied a mass-two candidate with eight leading crossings.
Both physical and high-precision checks are underway.

14:24–14:26 UTC. The sparse n=3 charged resolvent (17809524) found six
normal-ordered crossings at g=.001 and four at .01. The independent
50-digit product spectral calculation (17809526) reproduced them.
Team A supplied its first n=4 seed. The direct literal K2 and independent
rational matrix both have eight roots. The four-flavour K4 pilot (17809528)
measured the full 256-state interaction.

14:27–14:30 UTC. The finite-conversion researcher bounded omitted orders
with an exact rational grid recurrence and verified the entire real
momentum chart. The dedicated auditor independently checked the tail,
the determinant and the interval transformations, and reproduced the
n=4 finite-g 8,8,0 result with high-precision product spectra (17809533).
A separate 256-state physical run (17809535) measured the nonquadratic
norm at the same couplings. The auditor also checked the coordinator's
finite-port sector comparison and the manager's two-open-cell bound.

14:32–14:34 UTC. The full integer reconstruction (17809539) verified K₂
and K₄ on all 64 and 256 payloads at n=3 and n=4. The same allocation
reproduced the n=5 eight-crossing physical seed on the vacuum and one
particle. The literal researcher compared its coefficient matrix and
momenta directly with Team A. The finite researcher and auditor checked
two genuine quartet collisions by different projector calculations.

14:35–14:37 UTC. At the coordinator's request the group tested a
common density shift at the first n=4 seed and g=.0001. Exact rational
enclosures and independent 50/38-digit product spectra (17809543)
recovered eight crossings at μ+1e−10. The same job checked exact
positive semidefiniteness and the full quartic norm on every occupation.
The independent auditor checked the inertia, phase continuity, Fock
normal ordering, finite-g tail and shifted density. All allocations
finished with exit 0:0. Worker-to-worker comparisons, assumptions and
scope are documented in the auditor's review.

Git checkpoints included `7cf8d441` (physical projection) and
`a388f33f` (finite conversion and two-cell comparison), both pushed
under the shared lock. The final checkpoint includes the retuning,
exact norm, resonance and n=5 records.
