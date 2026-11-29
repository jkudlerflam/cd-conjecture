# Audited literal d=9 finite-coupling numerics

2026-11-28 campaign, completed checkpoint 2026-11-29 UTC.
**[Numerical and proved finite-sector results; independent AI audit;
no microscopic CFT theorem.]**

The modified physical nine-state, Hermitian, one-site-TI nearest-neighbour
model has been tested on three n=2 cells with fixed coefficients: nine
physical sites, 84,672 exact even-token states and all 64 Fock code states.
The literal low-band error against the complete finite-g second-order
operator falls by 16.04 when lambda is halved, consistent with a
fourth-order correction. An independent rational bound proves that the
complete 216,000-state selected tiling has exactly these 64 low states,
all in even parity. Other cell tilings and the thermodynamic limit remain
separate questions.

[RESULTS.md](RESULTS.md) gives the exact parameter tables, residuals,
precision limits and finite-sector comparisons. [CLAIMS.md](CLAIMS.md)
labels established statements and remaining gaps. The moderate numerical
point lies outside the published global selector hypotheses, and its
microscopic coefficient spread remains about 1e11–4e11. No central charge
was fitted or assigned.

The audit also exposed a large two-cell winding correction, confirmed
that the old coefficient-test point has no leading crossings, and fixed
an mpmath endpoint-index source bug while exactly reproducing the saved
70-digit roots. Full-Fock 60/80-digit coefficients and independently
checked reference-sea Wick contractions are retained; they are not
substitutes for an interacting infrared theorem.

- [RUNS.md](RUNS.md): all IAS allocations, failures, source hashes and results.
- [PROGRESS.md](PROGRESS.md): actual worker IDs, settings, tasks and checkpoints.
- [INTERFACE.md](INTERFACE.md): the frozen M3 data and conventions for Team C.
- [SHARED_SUMMARY.md](SHARED_SUMMARY.md): proposed coordinator text.
- [auditor/AUDIT.md](auditor/AUDIT.md): independent checks and limitations.

The three workers were explicitly launched with `gpt-6-astra`, reasoning
`max`, `fork_turns=none`; canonical IDs are `/root/literal`, `/root/solver`
and `/root/auditor`. The requested manager setting is the same; this chat
has no runtime introspection tool independently exposing that setting.
No substitution was requested. Independent agent review is not human review.

Only Team D files and the coordinator-authorized narrow endpoint correction
in prior `markerless_all_n_20261118/checks.py` and its README were edited.
Shared project/campaign summaries remain the coordinator's responsibility.
The modified all-n bond and the original d=9/10 family retain their distinct
hypotheses; no result is transferred to the mobile model.
