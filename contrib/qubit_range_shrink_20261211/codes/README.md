# codes: exhaustive search over minimal-gate codeword compilers (Theorem-1 family F)

Claude Opus 5.5 (agent `codes`) for Sal Pace, 2026-12-11. Not reviewed by a human; an adversarial agent will attack it.

**Bottom line.** Within the broad family F below (every code with a fixed set of varying positions, every gate window
that contains the varying positions of two consecutive words, the strongest possible gate on that window, Theorem 1
with or without SPACING), the ranges 9, 11, 12, 12, 13, 14 for d = 3..8 are optimal (d = 8 at range 13 and 12: none). **No new shorter compiler was found.** Exhaustive, **[checked]**
(SAT + brute-force cross-check). "Optimal" also needs the smaller ranges, because F is not obviously monotone in r.
These were run by the adversary (rows marked (adv) below). Ranges below those are excluded by lowerbound Thm A (F
compilers work for all h, so they lie in C_inv). F-optimality is not codeword optimality: the gadgets split compiler
(outside F) reaches d = 3 at 8 and d = 4 at 10. (See ../gapper/ for a range-9/10 gapped construction for d = 7/8,
under adversarial review.) A second, much weaker necessary condition (the legal sector alone) can already be
met at range 10 for d = 7, 8. So the gap from 13/14 down to 10 comes entirely from controlling *illegal*
configurations with the Theorem-1 proof.

## Family F (what was searched)

A frame is (l, D, c, [s, e)):

* words of length l. The positions D (with 0 ∈ D; this is no loss of generality, because rotating constant leading
  positions to the end of the word does not change the legal strings) may vary between words. Every other position
  carries a fixed bit c, the same for all words. Every code is of this form for some D (take D = all positions where
  some two words differ). Any alphabet A ⊂ {0,1}^D with |A| = d is allowed. In particular, **general codes
  (D = all l positions, c empty) are included**, not only comma-free codes or sync-bit codes.
* gate window [s, e) relative to the start of word 0, r = e − s, with s ≤ 0 ≤ l + max D < e. That is, any window
  that contains the varying positions of words 0 and 1. The matching-form bound (PROOF.md §3 of qubit_range3) says
  every data term must contain these positions. The window need **not** contain the whole words, and it may read
  any number of bits of the neighbouring words.
* gate = the **minimal gate** T(A): a window content is accepted iff it is the restriction of some concatenation of
  codewords aligned with word 0 at 0. Every gate that is on for all legal aligned windows contains T(A). EXCL, FIELD
  and SPACING forbid pairs of simultaneously active windows, so they are monotone: if T(A) violates them, every gate
  on that window does. CONS is not monotone and was imposed on T(A) only (caveat 1).
* fields D and D + l. Data term Γ h'_{fields} Γ, penalty −K'Γ + K'/l, exactly as in Theorem 1
  ([PROOF.md](../../qubit_range3_20261210/compiler/PROOF.md)).
* conditions CONS, EXCL, FIELD, plus SPACING (mode `spacing`) or without SPACING (mode `--nospacing`, the Remark after
  Theorem 1). LEGAL holds automatically for T(A) with r ≥ l (each aligned window forces the constants it covers, and
  each word's D-content is a field of an aligned gate).

The `--nospacing` mode is still an exact compiler with uniform gap. It needs K' = K + (l−1)(λmax(h) − λmin(h)), so the
gate chemical potential must scale with the bond's spectral width. That is one extra hierarchy between couplings, which
is worse on Sal's simplicity criteria. No design was found in either mode at the target ranges, so this cost is moot.

Frames enumerated: all l ≥ 2, all D ∋ 0 with |D| ≥ ⌈log2 d⌉ and l + max D + 1 ≤ r, all c up to a global bit flip, all
windows. For example, d = 8 at r = 13 has 938 frames, up to l = 10, and up to |D| = 6 (2^6 choose 8 alphabets).

## Results (all exhaustive over family F)

| d | known range | searched range, mode | frames | result |
|---|---|---|---|---|
| 3 | 9 | 8 and 7, with and without SPACING | 54 / 22 | none **[checked]** |
| 4 | 11 | 10 and 9, without SPACING (so also with) | 280 / 123 | none **[checked]** |
| 5 | 12 | 11 and 10, without SPACING | 169 / 70 | none **[checked]** |
| 6 | 12 | 11, without SPACING | 169 | none **[checked]** |
| 7 | 13 | 12, with and without SPACING; 11, without | 411 / 169 | none **[checked]** |
| 8 | 14 | 12, without SPACING | 411 | none **[checked]** |
| 8 | 14 | 13, with and without SPACING | 938 | none **[checked]** |
| 3..8 (adv) | | d=3: 6; d=4: 7, 8; d=5: 8, 9; d=6: 8, 9, 10; d=7: 9, 10; d=8: 10, 11; without SPACING (so also with) | 9 to 169 per run | none (all `unsat`), run by the adversary (`../adversary/logs/codes_missing_r.log`) |

[checked] by adversary, see ../adversary/ATTACK.md (independent brute force, no SAT: d=3 r=7,8 and d=4 r=9 have no
design without SPACING; d=3 r=9 re-finds the thermometer codes).

Sanity: the search re-finds the known d = 3 range-9 thermometer design (9 frames), 27 frames for d = 4 at range 11
without SPACING, and on the 2026-12-10 frames of d = 7 (r = 13) and d = 8 (r = 14) it finds valid alphabets
(`sanity_known.py`, `logs/sanity_known.log`). Every stats line shows only `unsat` / `spacing-impossible` (no
`iteration-limit`) for the negative cases. d = 8, r = 13: 938 frames, about 3 min per mode (`logs/sp_8_13.log`,
`logs/nsp_8_13.log`).

### Necessary condition alone: legal exclusion (`--legalonly`)

A weaker requirement is "legal-EXCL": in a legal string, no window at a non-aligned offset is accepted by the gate.
Some such condition is needed by any design whose data term is a single gated Γ h' Γ: an active non-aligned gate
would rewrite non-aligned bits of a legal string with generic amplitudes. **[heuristic]**: I did not write out the
genericity argument (cancellations between terms).

This condition is satisfiable much lower: d = 7 at r = 9 (words xxx011 minus one pattern, l = 6), d = 8 at r = 10
(words xxx0111, l = 7: the window is the two data fields around the unbordered marker 0111). Range 10 is the
matching-form minimum for d = 8 (l + 3). (`logs/legalonly.log`, **[checked]** by the SAT search only.)

So within codeword compilers the obstruction is the illegal "squeezed" configurations. In xxx0111, markers can sit
4 to 6 apart, and the fields of one gate then overwrite another gate's marker (CONS and FIELD fail). Theorem 1
excludes this. A proof technique that tolerates CONS violations, or a penalty separate from the data gate that pays
for squeezing, is the open route to ranges 10 to 12. I did not find one in the time available.

## Checks done on the search itself

* `xcheck_tablegate.py`: `frame.check` agrees with the 2026-12-10 `TableGate` checker on 400 random codes (D = all,
  window = full words plus k1, k2 extra bits). 0 disagreements, with all outcome classes represented.
* `xcheck_brute.py`: the SAT result agrees with brute-force enumeration of all alphabets (using `frame.check` only,
  with no SAT encoding) on every frame with C(2^m, d) ≤ 600. Cases: d=3 r=9 (46 frames, both modes 123), d=3 r=10
  (125), d=4 r=11 (158), d=2 r=7 no-spacing (79). 0 mismatches (`logs/xcheck_brute.log`).
* The SAT encoding of the pair conditions is checked on every model: the solver raises if the full checker finds an
  EXCL, FIELD or SPACING violation in a model.

## Caveats

1. CONS is imposed on the minimal gate only. A larger gate Γ ⊋ T(A) could in principle satisfy CONS where T(A)
   fails, while still passing the monotone conditions. Not searched.
2. Single gate type, one data term per offset, Theorem-1 proof only. Sums of several gated terms, general diagonal
   penalties, and non-sector proofs are outside F.
3. "None" means no SAT model: every frame's solver status is `unsat` (or `spacing-impossible`: SPACING needs r ≥ 2l).
   No run hit the CEGAR iteration limit.
4. No new design was found, so there was no new literal-Hamiltonian check.

## Reproduce

From this folder (numpy, python-sat): `python3 search.py d r [--nospacing] [--legalonly]`, logs in `logs/`. Small cases
take seconds. d = 7, 8 at r = 12 take 1 to 2 min. d = 8 at r = 13 takes about 3 min per mode (frames with |D| = 6 take
about 40 s each; memory capped at 3 GB). Cross-checks: `python3 xcheck_tablegate.py`, `python3 xcheck_brute.py d r [--nospacing] 600`.
