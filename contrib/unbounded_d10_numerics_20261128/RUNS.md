# IAS run ledger

2026-11-28. Manager-only submission through `python3 tools/typhon/typhon.py`. Frozen archives contain actual working-tree sources/inputs/recipes and batch helpers. Vectors remain remotely in `checkpoints/`, outside fetched results. Small archives/raw output/logs/accounting are committed here.

| Run | Slurm ID | Request | Allocation outcome | Solver time | Peak RSS |
| --- | ---: | --- | --- | ---: | ---: |
| [uc28-e-n10-20261128t2347](results/uc28-e-n10-20261128t2347/) |17797316|1CPU,2G,5min|COMPLETED,0:0,8s,typhon-node11|.597s|109,035,520B|
| [uc28-e-n12-20261128t2349](results/uc28-e-n12-20261128t2349/) |17797323|1CPU,2G,5min|COMPLETED,0:0,8s,typhon-node11|6.692s|625,856,512B|

N10 was independently checked on tiny systems before submission, then compared against the saved prior N10 table before N12 submission. Both use solver SHA256 `ca27c231ea0d1fe0b92bff888158d1670f7901816dfe51f045f7466207b65fa2`. All source/input/response/archive hashes are in [results/VERIFICATION.json](results/VERIFICATION.json).

N10: ground residual4.43e-15, response relative residual7.29e-13, maximum gamma tolerance change2.98e-11, prior table error2.33e-14. N12: ground residual7.66e-15, response relative residual7.37e-13, maximum gamma tolerance change3.49e-11. Symmetry, positivity, contact means, raw ground norm and canonical fermion sums pass.

Standard-library reproduction:

```sh
python3 contrib/unbounded_d10_numerics_20261128/verify_results.py \
  contrib/unbounded_d10_numerics_20261128/results/uc28-e-n10-20261128t2347 \
  contrib/unbounded_d10_numerics_20261128/results/uc28-e-n12-20261128t2349
```

IAS accounting timestamps use its local timezone; PROGRESS uses UTC. Run-name timestamps are unique identifiers, not exact submission timestamps.

## Measured continuation decision

The coordinator independently verified both fetched jobs and explicitly requested N14 consideration after publishing this checkpoint. This supersedes the initial avoidance of blind escalation. Worker estimates:20,058,300 states;291,216,800 CSR entries;3.575GB CSR;10.73GB predicted peak from N12, and14.76GB conservatively fully touched construction/symmetry arrays before allocator overhead. Proposed request:1CPU,24G,10min; predicted solver time about121s. [Exact estimate](compute/n14_estimate.json). After publication5f773c53, submitted `uc28-e-n14-20261129t0000`, Slurm17797368, with the proposed cap. This run is active and will be followed through completion/fetch/audit. N14 also lacks period10 harmonics.
