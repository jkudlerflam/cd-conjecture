# IAS run ledger

2026-11-28. Manager-only submission through `python3 tools/typhon/typhon.py`. Frozen archives contain actual working-tree sources/inputs/recipes and batch helpers. Vectors remain remotely in `checkpoints/`, outside fetched results. Small archives/raw output/logs/accounting are committed here.

| Run | Slurm ID | Request | Allocation outcome | Solver time | Peak RSS |
| --- | ---: | --- | --- | ---: | ---: |
| [uc28-e-n10-20261128t2347](results/uc28-e-n10-20261128t2347/) |17797316|1CPU,2G,5min|COMPLETED,0:0,8s,typhon-node11|.597s|109,035,520B|
| [uc28-e-n12-20261128t2349](results/uc28-e-n12-20261128t2349/) |17797323|1CPU,2G,5min|COMPLETED,0:0,8s,typhon-node11|6.692s|625,856,512B|
| [uc28-e-n14-20261129t0000](results/uc28-e-n14-20261129t0000/) |17797368|1 CPU,24G,10min|COMPLETED,0:0,249s,typhon-node8|245.876s|9,033,125,888B|

N10 was independently checked on tiny systems before submission, then compared against the saved prior N10 table before N12 submission. All three use solver SHA-256 `ca27c231ea0d1fe0b92bff888158d1670f7901816dfe51f045f7466207b65fa2`. All source/input/response/archive hashes are in [results/VERIFICATION.json](results/VERIFICATION.json).

N10: ground residual4.43e-15, response relative residual 7.29e-13, maximum gamma tolerance change2.98e-11, prior table error2.33e-14. N12: ground residual7.66e-15, response relative residual 7.37e-13, maximum gamma tolerance change3.49e-11. Symmetry, positivity, contact means, raw ground norm and canonical fermion sums pass.

Standard-library reproduction:

```sh
python3 contrib/unbounded_d10_numerics_20261128/verify_results.py \
  contrib/unbounded_d10_numerics_20261128/results/uc28-e-n10-20261128t2347 \
  contrib/unbounded_d10_numerics_20261128/results/uc28-e-n12-20261128t2349
```

IAS accounting timestamps use its local timezone; PROGRESS uses UTC. Run-name timestamps are unique identifiers, not exact submission timestamps.

## Measured continuation decision

The coordinator independently verified both fetched jobs and explicitly requested N14 consideration after publishing this checkpoint. This supersedes the initial avoidance of blind escalation. Worker estimates:20,058,300 states;291,216,800 CSR entries;3.575GB CSR;10.73GB predicted peak from N12, and14.76GB conservatively fully touched construction/symmetry arrays before allocator overhead. Proposed request:1CPU,24G,10min; predicted solver time about121s. [Exact estimate](compute/n14_estimate.json). After publication5f773c53, submitted `uc28-e-n14-20261129t0000`, Slurm17797368, with the proposed cap. The run completed exit 0:0 and was fetched/verified. Actual solver time was 245.88s versus the 120.57s estimate; actual peak RSS was 9.03GB versus the 10.73GB scaled estimate and 24GB cap. The timing forecast was optimistic; no further exponential basis escalation is requested. N14 also lacks period10 harmonics.

N14 ground residual: 1.0083e-14. True relative response residual: 8.5138e-13. Maximum gamma change from rtol 1e-9 to 1e-12: 1.4184e-11. Local T14=.09300515165415159/t. The same source/config/archive/accounting checks pass. Temporary gateway banner timeouts delayed observation but did not cause a Slurm failure. All three jobs are complete; large vector checkpoints remain remote.
