# IAS Typhon runs

All jobs requested one CPU, 2 GB and five minutes with account physics
and short QoS. The manager used the repository wrapper to submit,
check status and logs, fetch, then verify source/result hashes and the
allocation exit state. The small source tarballs include the actual
submitted files. [Verification script](retain_run.py)

| Run and allocation | Elapsed | Purpose | Evidence |
|---|---:|---|---|
| d7a07-branches-2132, 17873132 | 23 s | Ten mass panels for a reciprocal five-pair seed. A multiprecision physical refit verified the surviving solution. | [Accounting and hashes](data/d7a07-branches-2132/verified.json), [refit](branches/pilot_refit.json) |
| d7a07-skew-2132, 17873155 | 3 s | Simultaneous Pfaffian degeneracies at two endpoints, 31 discrete masses. | [Accounting and hashes](data/d7a07-skew-2132/verified.json), [raw residuals](data/d7a07-skew-2132/results/endpoints.json) |
| d7a07-trace-2137, 17873208 | 34 s | Continuation across 51 masses with four prescribed reciprocal pairs and tests on the residual quartic. | [Accounting and hashes](data/d7a07-trace-2137/verified.json) |

All three allocations completed with exit status 0:0. The reciprocal
searches are finite numerical searches. The rational and interval
checks in this contribution certify individual inputs and stated
exclusion sets.
