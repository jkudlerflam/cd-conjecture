# Audit: contrib/qubit_range_shrink_20261211 (WIP), 2026-12-11

**Summary:** I could not break anything. The linear necessary condition, its exhaustive search (no d=7 at range ≤8 in class C_inv) and its certificates all hold up against independent checks. The SYNC designs really do compile exactly at range 9 (d=7) and range 10 (d=8, l=7 only). One SYNC design (d=8, l=6) fails as a full compiler, and none of the SYNC designs has a proven gap yet. Some assumptions are missing from the written scope: they need to be stated before any of this is called a result.

All scripts and logs are in /tmp/audit/range/. Nothing in the repo was modified.

## 1. lb_linear.py: is the "exact linear necessary condition" actually necessary?
**Survives (it is necessary within C_inv), with gaps in how the scope is stated.**
- *Independent brute force* (`brute.py`, `compare.py`, `compare.log`). On a finite ring (N=4–7 words), I solved the full system <τ|ΣT^iQT^-i|σ> = parent or 0 for an arbitrary complex Q, using random numeric bonds. This code shares nothing with lb_linear. Out of 13 word sets (the logged maximal sets, those sets plus one more word, and random sets, at r=6,7), there were **0 mismatches** with lb_linear. That covers 4 pass and 9 fail verdicts. Random-set testing was cut short (the run was stopped).
- *Real-symmetric parents*: lb_linear treats h(u→v) and h(v→u) as independent symbols. That makes the test stronger than necessary when the parent family is real-symmetric (for complex-Hermitian bonds it is fine, because they span all matrices over ℂ). I re-ran their DFS with tied symbols (`tied.py`, `dfs_tied.py`). The maximum d is unchanged: 4 at r=7 and 6 at r=8. No set changes verdict at (r,d) = (5,3), (6,4), (7,5). **Harmless in practice.**
- *Hidden assumptions (gap, wording)*. None of these is in the README, and Lemmas 2–4 cited in docstrings are not in the README either.
  - (a) The encoding is the canonical basis map. There is no diagonal phase or gauge, which could depend on h, and the codewords are frozen.
  - (b) V_0 (one alignment) must be exactly invariant. Mixing between alignments is excluded.
  - (c) The compiler must work for a positive-measure set of bonds. It is not a bound for a specific sparse family like the trimer or wall families.
  - (d) It must work on rings with N above the context size.
- *Gauge robustness* (`dfs_kinds.py`): at r=8, 460 of 487 DFS kills are duplicate-LHS conflicts whose two targets have different **moduli** at a random real-symmetric bond. So no phase gauge can rescue them. The other 27 are "combination" kills, all on sets of ≤3 words with l≤3, which this argument does not cover. One spot check (01/11) is robust by hand. So (a) is **likely harmless but unproved**.
- Lemma 2 (feasibility is inherited by subsets) and Lemma 4 (sp ≤ r−l, which follows from the double-shape span) check out on reading.

## 2. lb_search logs: "max d passing" r=4..9
**Survives for r ≤ 8. r=9 cannot be checked yet.**
- The search is exhaustive branch-and-bound, with no solver and no timeouts. It uses exact rational elimination, and there is no symmetry reduction (the complement symmetry is noted and left unused). The candidate reduction (data region min(l, r−l) plus a constant suffix, l ≤ r−1) is valid.
- I reproduced max_d = 4 (r=7) and 6 (r=8) with an instrumented re-run. This re-run uses their DFS, so it is not independent.
- The r=9 log is **truncated** after l=5, c=0. There is no r=9 claim yet, so the lower bound for d=8 at r=9 is open.
- Consistency: lb_linear passes the d=7 SYNC set at r=9 and fails it at r=8 (span).

## 3. Certificates (verify_cert.py)
**Survives.** No certificate files are committed. I generated certificates with `check(..., want_cert=True)` for 4 killed sets (r=6 and 8; all duplicate-lhs) and checked them twice: with their verify_cert.py, and with my own window-scan plus numeric-bond check (`cert_check.py`). Every one passes: the LHS cancels exactly and |RHS| is 0.4–1.9 at a random complex h. Caveat: no "combination" certificate was exercised.

## 4. SYNC upper bounds (search_sync_9_10.log, sync_upper.py)
**Exact compilation in C_inv survives. "Compiler" in the gapped range3 sense: gap (not proved; one design broken).**
- d=7, r=9, l=6, words xxx001 for every xxx except 001 (the same words as the range-13 design) (`sync_audit.py`, `sync_n4.log`):
  - The SYNC disjointness holds.
  - Applying Q to every legal state on rings N=3 and 4 gives **leak 0** and **H|V0 = parent exactly (error 0)**.
  - The legal sector can be recognized locally at range 9: the count of locally legal cyclic strings equals l·d^N for every L ≤ 48 (transfer-matrix traces).
  - But the aligned-gate density can reach **0.25 > 1/l = 0.167**. So the range3 Theorem-1 penalty K(L/l − #gates) can go negative, and the range3 gap proof (EXCL/SPACING) does not apply.
  - Full exact diagonalization at L=18 (`ed.py`, `ed_s0.log`), with the penalty set to K·#(forbidden 9-windows): the legal spectrum equals 6 copies of the parent to 3.5e-13, with zero leak. The lowest illegal state is 2.41 above E0+K at K=0.5. That is one seed and only L=18 = 2r, and the runs for other K values timed out.
  - **Promising, but the gap is unproved.**
- d=8, r=10, l=7 (`0xx0001`-type, 8 words): leak 0 and exact on N=2,3,4, locally recognizable up to L=49, gate density 0.25 > 1/7. **Same status as d=7.**
- d=8, r=10, l=6 (`000001, 000101, …`): exact in C_inv on N=3, but **not locally recognizable at range 10**. At L=24 there are 24976 locally legal cyclic strings versus 24576 legal ones, and the mismatch grows from there. A range-10 penalty therefore has spurious zero-energy states, so **this design is broken as a range-10 gapped compiler**. Use l=7 instead.

## 5. codes/ (minimal-gate frame SAT search)
**Survives as a statement about family F (Theorem-1 conditions). It is not a lower bound.**
- Their claim "the minimal gate is WLOG" is valid only for the monotone conditions EXCL, FIELD and SPACING. CONS is not monotone. I checked whether this matters for the only finished non-trivial log, d=7 r=12 with SPACING (`cons_probe.py`, using a local pysat install in /tmp/audit/pylib): **0 of 411 frames** satisfy even the monotone pair clauses. So the "no frame" result does not depend on the minimal-gate choice there.
- 206 frames are excluded only by "SPACING needs r ≥ 2l". That is a Theorem-1 artifact, and the SYNC d=7 r=9 design is exactly a design outside it.
- The logs sp_8_13, sp_8_14 and nsp_7_12 are empty (the runs have not finished).

## What the team should state before reporting
1. Define class C_inv explicitly in the README, including assumptions (a)–(d) and that no gap is required. Add Lemmas 2–4.
2. The SYNC r=9 and r=10 constructions are not compilers in the range3 sense until a uniform gap is proved. The EXCL-based proof does not apply, so a new argument (or at least multi-L exact diagonalization) is needed. Drop the l=6 d=8 design.
3. Finish r=9 (needed for d=8) and store a few combination-type certificates.
