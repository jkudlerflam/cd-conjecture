# Fixed-d mechanisms and minimality audit

2026-11-28. Team B of the [unbounded-c campaign](../unbounded_c_campaign_20261128/README.md).
**[Proved; independently agent-checked.] First audited mechanism results;
no new microscopic unbounded-c theorem.**

The target is a family of Hermitian one-site translation-invariant nearest-neighbour
bonds on one fixed physical `C^d`, with each member's coefficients fixed before
the thermodynamic limit, and unbounded total nonchiral unitary compact Virasoro
central charge across members. Every marker, vacancy and auxiliary state counts
towards physical d. This contribution audits mechanisms and restricted
obstructions; it does not claim that nine states are necessary.

The main result is an exact correction to a possible minimality argument:
for zero-field hopping `T=J S`, with Hermitian reflection J and positive S,
the free charge is `n-2 rank(B)`, where B is the cross-parity block of S.
Positivity alone does not give the often quoted `n mod 2` count. Even when
B has maximal rank, a uniform field yields a robust c=2 counterexample on
an open interval. Its literal physical-d=4 realization has ten Pauli
monomials and coefficient spread 5/2. This is a finite exact free example,
not an unbounded-c family or a realization of the seven-state carrier's S.
See [the exact rank proof](restricted/REFLECTION.md),
[independent audit](audit/REFLECTION.md) and
[literal bond](alternatives/RESULTS.md).

Other checked results are the sharp bound `c<=qR` in the **microscopic
exactly quadratic** q-orbital range-R class, the exact contiguous-block
cost `d_block>=2^(A-1)` for A-site cluster strings, and the rank-one
stationary-marker separator lemma. A normalized d=2 XX example has
velocity tending to zero while its coefficient spread tends to two;
compactness and a bound on `sum c_a v_a` therefore need extra hypotheses.
An exact Ising example also shows why arbitrarily good finite-target
simulation alone does not transfer a thermodynamic CFT.

Two complementary researchers and a separate auditor independently derived
the decisive claims and communicated counterexamples to one another.
[PROGRESS.md](PROGRESS.md) records actual identifiers and settings;
[CLAIMS.md](CLAIMS.md) records exact scope and audit status. No universal
d>=9 claim follows. A separate cross-audit now independently certifies
Team A's **n=2 and n=3 leading symbols at physical d=7**, including all
unordered pair-sum separations. At n=3 independent complex LL/RR swaps
are essential for the supplied point. The exact general-n projected-control
family and the formal leading onsite cancellation have also been proved.
See [n3 audit](audit/TEAM_A_N3_AUDIT.md) and
[the physical control limits](restricted/TEAM_A_CONTROLS.md).

These are two finite leading-band members. Neither identifies a microscopic
CFT or proves arbitrary n. The n3 point has small velocities and weak
real/imaginary coefficient spread about 2.90e4; its seven-state count is
therefore reported separately from simplicity and robustness. A bounded
scan that missed this point is retained as a documented failed route.

Workers own `restricted/`, `alternatives/`, and `audit/` respectively. The manager
owns the files at this directory's top level, handles all Git synchronization,
and would handle any IAS submission. No substantial numerical job is planned
until an analytic or small exact check establishes a need.

The exact-arithmetic checks in [RUNS.md](RUNS.md) use only Python's standard
library and have no many-body size extrapolation. Preserved input snapshots
and hashes make the peer audits reproducible. The manager reran the relevant
independent implementations. No Team B IAS job was needed or remains active.

[INTERFACE.md](INTERFACE.md) supplies compact results and requests to other teams.
[SHARED_SUMMARY.md](SHARED_SUMMARY.md) is the coordinator's integration input.
AI assistance is by the explicitly requested GPT-6 Astra / Max manager and
workers. Agent checks do not imply independent human review.
