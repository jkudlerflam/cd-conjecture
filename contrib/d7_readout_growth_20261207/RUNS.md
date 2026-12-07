# Run and replay record

From this contribution directory, use Python 3 with NumPy, SciPy and
python-flint. The manager replay used Python 3.12.3, NumPy 2.5.5,
SciPy 1.18.1 and python-flint 0.9.0.

```sh
python verify.py
```

The replay starts with the fetched IAS bracket, reconstructs the two
six-bit literals, and runs the four six- and seven-bit point certificates.
It also repeats the six-bit rational checks, both perturbation boxes,
the seven-bit off-circle enclosures, the literal clock-word counts,
the sector margins, and the independent rank calculations. The two
slice and rounding search outputs include elapsed time, which is
omitted from their comparisons. The other certificate comparisons
are byte-for-byte. Local derivatives and guard signs use ball
arithmetic. Matrix-entry or determinant residuals from the initial
search serve only to propose parameters. [Replay](verify.py) ·
[Independent derivations](audit/README.md)

## IAS allocation

| Run | Slurm ID | State and exit | Allocation | Elapsed |
|---|---:|---|---|---|
| d7wr-dec07-six-2130 | 17873119 | COMPLETED, 0:0 | typhon, physics/short, one CPU, 2 GB, five-minute limit | 10 s |

The preceding local three-mass pilot returned 63 real candidate
directions. Its coarse sign pairings failed midpoint continuation.
The production job evaluated 34 masses from 1.855 to 3.3 with seed
127561. It returned 779 real candidate directions and 15 tentative
brackets. The largest row-normalized residual among the retained
projective candidates was 1.095e−9. Ten initial guesses converged
under the independent 448-bit six-node Newton fit. The retained
six-bit inputs came from zero-based bracket 5. [Pilot](projective/pilot.json) ·
[Physical fit at bracket 5](six_proposal_5.json) ·
[Independent fixed-mass branch checks](projective/fixed_scan.json)

The manager submitted, monitored and fetched this single CPU job
through `python3 tools/typhon/typhon.py`. The verified archive includes
all four actual source and recipe files, the manifest, environment
and batch scripts. The replay checks both archive and raw-result
SHA-256 digests, every archived source hash and the Slurm allocation.
No further cluster work is active. [Recipe](projective/mass_scan.job.json) ·
[Raw output](data/d7wr-dec07-six-2130/results/trace6.json) ·
[Source archive](data/d7wr-dec07-six-2130/snapshot.tar.gz) ·
[Hashes and run checks](data/d7wr-dec07-six-2130/verified.json)

The other nine converged six-bit fits and subsidiary phase trials
are in `search_results/`. Their labels refer to the bracket numbers
in the raw IAS output. The two physical seven-bit search routes
are the three-anchor [fixed-size fit](continuation/README.md) and
the three-insertion [size interpolation](lift7.json). Only their
physical endpoints enter the finite-member claims.
