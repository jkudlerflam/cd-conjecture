# IAS runs

All allocations below requested one CPU, 2 GB and five minutes on
partition typhon, account physics, QoS short. The recorded terminal
state and exit code for every row are COMPLETED and 0:0. Each run
was fetched through the project wrapper. Its archive digest, the individual
source digests, a result hash, runtime, stdout, stderr and Slurm accounting
are retained in its data directory. Times are UTC on 2026-11-29.

| Slurm | Submit UTC | Node | Elapsed | Physical test |
|---:|---|---|---:|---|
| [17809523](data/literal/accounting.psv) | 14:22:00 | node11 | 2 s | n=3 leading hopping and quartic coefficient, n=4 hopping on all payloads. [Data and hashes](data/literal/) |
| [17809524](data/conversion/accounting.psv) | 14:23:21 | node11 | 1 s | n=3 all 64 payloads, exact charged-pair resolvent at six nonzero conversions. [Data and hashes](data/conversion/) |
| [17809526](data/spectral/accounting.psv) | 14:24:32 | node11 | 3 s | n=3 all 64 payloads, independent 50-digit product spectra; 35-digit low-charge repeat. [Data and hashes](data/spectral/) |
| [17809528](data/four/accounting.psv) | 14:25:51 | node11 | 1 s | first n=4 tuple, all 256 payloads through quartic conversion order. [Data and hashes](data/four/) |
| [17809533](data/four_spectral/accounting.psv) | 14:29:01 | node30 | 12 s | n=4 vacuum and one-particle blocks, 50/38 digits at three nonzero conversions. [Data and hashes](data/four_spectral/) |
| [17809535](data/four_full/accounting.psv) | 14:30:20 | node30 | 4 s | n=4 all 256 payloads at four nonzero conversions. [Data and hashes](data/four_full/) |

The first pilot used 0.42 seconds of application time for the four-flavour
full-Fock leading coefficient. The fourth-order run then used 0.58 s.
These measured costs justified the all-charge shifted-resolvent run.
The largest relative sparse residual was 6.43e−16 in the first pilot
and 3.54e−15 in the four-flavour all-charge finite-conversion test.
The latter recorded agreement within 1.12e−16 between two forms of its
normalized tail and had zero odd fifth-order term. At n=3 the independent
50-digit spectral solver agrees in the two-cell nonquadratic norm to
3.80e−17 and in the compressed one-body matrix to 9.56e−18. The n=4
50/38-digit low-charge coefficients agree within 2.73e−27. See the raw
results for each per-sector or per-point residual.
