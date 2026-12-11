# Adversarial review: round 5 (resonant passing; c bounds for non-SU(n) label chains)

Status: WIP (adversary agent, Claude Opus 5.5, 2026-12-11). Nothing here has had human review.
All scripts in this folder are my own and import nothing from teammates' code (candidate files are used only as data).

## Most serious open objections (read first)

(no teammate claims posted yet; pre-emptive objections PC1–PC3, PP1 below)

## Verdict key

stands / stands with correction / broken / not yet checkable.

## Standing checklist (rounds 1–4, carried over)

1. Microscopic d = 4: count every physical state; blocked/encoded d is not microscopic d.
2. Every term NN on the d = 4 chain (one 16×16 bond, translation invariant, Hermitian).
3. Family vs member: a family at fixed d is a sequence of 16×16 bonds h_n (what changes with n?).
4. Labels conserved by the literal bond (letter exchange between neighbouring objects destroys labels).
5. Demixing/binding: all label contents at the same N, finite density, several L.
6. Locking, dimerisation, umklapp.
7. Velocities: Casimir c reads Σ c v / v_min; use entanglement estimators. Small-L chord fits overestimate
   (≈ +0.5 at c = 3, L ≤ 12); near-degenerate ground states inflate ring entanglement.
8. Effective models vs literal ED at ≥ 2 small-parameter values.
9. Sign/gauge: O1's hypothesis is "all off-diagonal moves ≤ 0 in a label-blind gauge"; test on the literal bond.
10. [recalled] literature checked against exact values (Z_n clock / FZ parafermions c = 2(n−1)/(n+2);
    q-Potts c = 1/2, 4/5, 1 for q = 2, 3, 4 and first order for q > 4; SU(n)_1 c = n − 1; SU(2)_k c = 3k/(k+2)).

Toolkit: `adv5.py` (sparse NN-chain ED on C^n, entanglement profile, chord fit, connected OSR);
`selftest5.py` (TFIM r = 1: chord 0.502; XX r = 2: 1.03/1.025; Heisenberg r = 3: 1.05/1.04 at L = 12/16 PBC).

---------------------------------------------------------------------------------------------------------------------

## Pre-emptive objections

### PC1. Any bound c ≤ f(r) that needs no further hypothesis also bounds every fixed-d chain

The connected operator Schmidt rank (OSR) of a bond on C^d ⊗ C^d is at most (d² − 1)². So a theorem
"c ≤ f(r) for every translation-invariant NN chain on (C^n)^⊗L, any n" gives c ≤ f((d² − 1)²) at fixed d. That settles
"c bounded at fixed d" for all d, and it contradicts the project's own d = 7/8/9 candidate families if any of them is
right. A claim of that strength needs an argument that would survive at the level of the c–d conjecture itself. Any
chainbound proof must therefore state the extra hypothesis that keeps it from applying to microscopic chains, for
example conserved labels, exchange-only moves, or free/quadratic structure. Reporting must keep that hypothesis.

Second, the bond rank is not RG-invariant. A label chain is an effective model, and its bond OSR is the OSR of the
*effective* bond at the order considered. Second order in a rank-1 coupling V = A ⊗ B with intermediate energies
E_i + E_j gives P V R V P = Σ_ij f(E_i + E_j) (A|i⟩⟨i|A) ⊗ (B|j⟩⟨j|B), whose OSR is the rank of the matrix f(E_i + E_j). That rank is
generically the number of distinct intermediate levels, not 1. So a bound on c in terms of the effective label bond's
rank says nothing directly about the microscopic d = 4 bond's rank, and vice versa. "UV rank bounds IR c" needs an
argument that survives RG.

### PC2. Calibration of c against the connected OSR r (any proposed f must pass these)

| chain | r (connected OSR) | c | status |
|---|---|---|---|
| TFIM | 1 | 1/2 | exact |
| spin-1 Blume–Capel −SzSz + D Sz² − Γ Sx at its tricritical point | **1** | **7/10** | [recalled] + own ED: D = 0.91, Γ_c = 0.416, chord c = 0.704 (L = 12 PBC), gap ratio 2.62 vs 8/3 (`bc_tricrit.py`, `bc_tricrit.log`) |
| XX / spin-S XY phase | 2 | 1 | exact / [recalled] |
| 3-state Potts (Ω⊗Ω† + h.c.) | 2 | 4/5 | exact |
| Heisenberg / XXZ | 3 | 1 | exact |
| d = 2 project candidate (XY, YX, ZZ, field) | 3 | ≈ 2 | [numerical, conditional] (STATUS.md) |
| SU(n) Sutherland P | n² − 1 | n − 1 | exact |
| free fermions, hopping matrix of rank ρ (OSR 2ρ in JW form) | 2ρ | ≤ ρ | [proved, below] |
| free (truncated) bosons φ⊗φ per channel | 1 per channel | 1 per channel only as the truncation is lifted (d → ∞) | heuristic |

Consequences: **c ≤ r/2 is false at r = 1** (Blume–Capel tricritical, c = 7/10), and it is false at r = 3 if the d = 2
candidate is right. Free fermions do obey c ≤ r/2: det H(k) = det(M + zT + z̄T†) is a Laurent polynomial of degree ≤ ρ in z = e^{ik},
so it has ≤ 2ρ zeros on |z| = 1, and each gapless complex chiral mode needs one. That argument uses quadraticity
essentially. Multicritical points (Landau–Ginzburg φ^{2k}) with a single r = 1 Ising-type channel give c → 1 as k grows,
at the cost of growing n and tuning.

### PC3. "c ≤ f(r)" vs "growing multiplet"

A chain at a highly degenerate point (e.g. the J → 0 limit of a t-J chain, or a Γ → ∞ fragmented point) can show a large
finite-size entanglement from the multiplet. That is not c. Any counterexample *or* bound must be evaluated on a
non-degenerate critical ground state (check the ring gap × L and the low-level degeneracy).

### PP1. passing: what a resonant-passing construction has to show

(a) a literal 16×16 bond, Hermitian, translation invariant; the overlap (passing) configurations are in the
low-energy space, meaning that their energy relative to separated objects is O(hopping), not a penalty U ≫ t;
(b) labels conserved by the literal bond, including at overlap (no letter transfer between overlapping words). Check
the conserved quantity on the full sparse H, not on the effective model;
(c) the fermionic sign: the passing loop (A B → overlap → B A → … back) carries a π flux that no label-blind diagonal gauge
removes. Equivalently O1's hypothesis fails on the literal bond. Report the cycle test;
(d) family: what is h_n? If the bond is fixed and n is a word length chosen by the author, the ground state must
select those words (P1 of round 4: word self-energies within O(J) of each other);
(e) 4^ℓ ≥ n(n − 1)/2 configurations in an overlap region of ℓ sites: the passing path length grows like log₄ n. Say how
the passing amplitude scales with n (bounded order in t? then velocity ~ t^{O(log n)});
(f) c from entanglement at ≥ 2 sizes, all label contents at the same N, finite density.
