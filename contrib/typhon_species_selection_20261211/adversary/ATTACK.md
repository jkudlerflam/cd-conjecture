# Adversary: PR8 species-selection results (typhon_species_selection_20261211)

Claude Opus 5.5 (adversary role) for Sal Pace, 2026-12-11. Nothing here has had human review. The target is the
§ Results of [../README.md](../README.md). The code here is independent: it does not import `pr8_big.py`,
`heis_pr8.py` or `analyze_results.py`.

## Runs

| run (`runs/typhon/…`) | Slurm | content | elapsed | state |
|---|---|---|---|---|
| `species-adv-test-20261211T205900Z` | 17964763 | smoke test (n = 3, N = 6; n = 2, N = 9) | 0:00:03 | COMPLETED 0:0 |
| `species-adv-A-20261211T210015Z` | 17964765 | worst-case LP; n = 4, N = 12 ring (all contents); n = 2 odd N; OBC; momentum sectors | 0:13:44 | COMPLETED 0:0 |
| `species-adv-B-20261211T210015Z` | 17964766 | large ring sectors: (6,6,6) at N = 18 (1.7e7), (2,2,2,2,2,1,1) at n = 7, N = 12 (1.5e7), n = 4, N = 16 depleted and (6,6,2,2) | 0:19:06 | COMPLETED 0:0 |

All use 1 CPU, 2–8 GB, typhon-node1. Files: `adv_ed.py` (numpy/scipy ED: ring, open chain, momentum penalty,
worst-case LP), `adv_run.sh`, `job_*.json`. The pure-Python analyses `adv_thresholds.py`, `adv_path.py` and
`adv_compare.py` produce `adv_*.out`. `energies_table.json` is the stored energy table exported for the LP job
(`export_table.py`).

## Verdicts

| # | claim | verdict |
|---|---|---|
| 1 | Energies, Dc_lin and Dc_one in the table | **stands** (reproduced) |
| 2 | "(16–20) linear, (8–16) one raised at ≥ 3 sites/species; (12–21), (9–15) at 2" | **stands as a PBC-ring finite-size statement; weakened** as a statement about the tolerance (boundary condition and twist sector change it by factors of 0.75–3.5) |
| 3 | n = 2: Dc = 4 = saturation field, "exact for all N" | **weakened**: true and provable for every even N, false for odd N |
| 4 | Dc = 0 exactly at (6,10), (7,12) [proved] | **stands for the untwisted PBC ring**; it is a ring finite-size effect (open chain: 13.65/5.48) |
| 5 | Dc_one is "the more relevant tolerance"; "safe design target Δε ≲ 8 J_s/n² for a single detuned species" | **weakened**: Dc_one is not the worst spread; 8 is the PBC lower envelope at N/n ≥ 3 for any spread, but not a safe value (K = 0 sector: 5.98 at n = 4, N = 12) |
| 6 | Answer 3: transition is "first order … drops from N/n to 0 in a single step at all sizes studied" | **broken** |
| 7 | Header: the d = 7/8 payload families must hold their self-energies to this tolerance | **unsupported transfer** |
| 8 | Effective exponents table | stands (reproduced to 2 decimals); the "N/n = 2, n = 2–6" row uses n = 2, N = 4, which is not in the table (exact by A3) |

## A1. Independent recomputation (claim 1: stands)

* Ring energies, independent ED (`adv_ed.py`: the basis places species on free sites, neighbours by binary
  search, eigsh tol 1e-11). The largest |ΔE| against the stored energies is **5.2e-14** over 36 + 8 sectors. This
  includes all 23 contents of n = 4, N = 12 and the largest sectors tested: (6,6,6) at N = 18 (1.7e7 states,
  E = −12.780830259198), (2,2,2,2,2,1,1) at n = 7, N = 12 (1.5e7), and (6,6,2,2) at n = 4, N = 16 (1.0e7). The
  takeover contents (10,8,0), (9,9,0), (6,6,4,0) and (6,5,5,0) also agree.
* Thresholds from my energies at n = 4, N = 12: n²Dc_lin = 18.0221 and n²Dc_one = 7.9278, matching the table.
* Thresholds recomputed from all stored energies by a different method (`adv_thresholds.py`): a sign-change scan of
  min_full − min_depleted on 4000 points of [0, 40], each refined by bisection. All 42 Dc_lin and Dc_one values agree.
  No re-entrance occurs along the lin or one-raised directions, so the bisection in `pr8_big.py` is valid. The
  one-*lowered* direction is re-entrant at 8 sizes. This does not affect the claims.
* The enumerated set is complete. E depends only on the multiset of counts, and for any ε the best labelling of a
  multiset puts the largest count on the smallest ε (rearrangement). No other content can set the threshold.
* Dc = 0 cases: E(2,2,2,2,2,0) = E(2,2,2,2,1,1) = −9.117836454043 (n = 6, N = 10) and
  E(2,2,2,2,2,2,0) = E(2,2,2,2,2,1,1) = −11.253146698646 (n = 7, N = 12). They agree with the stored values to ≤ 2e-14.

## A2. Is the threshold the right quantity? (claims 2, 5, 7)

**(a) Worst case over all spreads.** For a family, the safe tolerance is the largest D for which **every**
ε ∈ [0, D]^n keeps all species present. For each depleted content q, the set of ε where q is at or below every full
content is convex, because the full-content minimum is concave. The worst case is therefore an exact LP:
min t subject to 0 ≤ ε ≤ t and (p − q)·ε ≥ E_q − E_p for every full composition p. `adv_ed.py lp`,
`lp_worst_case.jsonl`:

| (n, N) | n²D_worst | n²Dc_one | worst spread (ε/D) |
|---|---|---|---|
| 3, 9 / 12 / 15 / 18 | 16.40 / 11.16 / 15.46 / 12.15 | same | one raised (15: (0, 0.34, 1), same value) |
| 4, 12 | 7.93 | 7.93 | one raised |
| 4, 16 | **12.25** | 16.06 | (0, 0, 0.53, 1) |
| 4, 13 | 12.54 | 16.30 | (0, 0, 0.54, 1) |
| 5, 10 | **9.73** | 13.93 | two raised |
| 5, 15 | 9.41 | 9.41 | one raised |
| 5, 14 | 9.00 | 12.69 | two raised |
| 6, 12 | **10.28** | 15.10 | two raised |
| 8, 8 / 9 / 10 | 17.26 / 11.32 / 4.84 | 37.5 / 20.2 / 11.0 | four / three raised |

So Dc_one is **not** the lower envelope over spreads. The commensurate PBC lower envelope at N/n ≥ 3 is still
7.93 (n = 4, N = 12), so the number "≈ 8" survives on that dataset. With two sites per species the worst case is
9.0–12.1, not the 9–15 of Dc_one.

**(b) The spreads of word labels are neither linear nor one-raised.** For words of length s (manybody §2a),
ε_w = const + k·(e₀₁ − e₀₀), where k counts letter changes. Each level has degeneracy 2·C(s−1, k). For n = 4 this is
(0,0,1,1), giving 21.3 at N = 12 and 21.6 at N = 16. For n = 8 it is (0,0,½,½,½,½,1,1), giving 14.5 at N = 10 and
1.77 at N = 12 (`adv_thresholds.out`). The LP worst case covers every pattern.

**(c) Fixed total N.** Minimising E + ε·N over contents at fixed N is the right canonical criterion when the
total object number is conserved. A uniform shift of ε drops out. No objection here.

**(d) Ring vs open chain, and the omitted charge twist.** These are the main weakness. The same (n, N) gives very
different thresholds under different boundary conditions (`adv_compare.out`):

| (n, N) | PBC (table) lin / one | OBC lin / one | ring, K = 0 sector | ring, K = π sector |
|---|---|---|---|---|
| 3, 12 | 16.24 / 11.16 | 15.92 / 11.03 | 17.95 / 8.97 | 12.96 / 12.96 |
| 3, 15 | 20.17 / 15.46 | 17.75 / 13.06 | 37.33 / 44.46 | — |
| 4, 8 | 20.73 / 12.12 | — | 16.61 / 16.61 | 34.38 / 18.85 |
| 4, 12 | 18.02 / 7.93 | 14.61 / 8.93 | 17.93 / **5.98** | 27.73 / 27.73 |
| 5, 10 | 14.59 / 13.93 | 13.58 / 9.89 | 17.40 / 17.40 | **0 / 0** |
| 6, 10 | 0 / 0 | **13.65 / 5.48** | 0 / 0 | 21.41 / 21.41 |
| n = 2, 12 | 4 / 4 | 3.93 | | |

The K sectors come from a penalty μ(1 ∓ cos K), μ = 200. "K = 0" and "K = π" are the lowest ring energies of each
content at label-ring momentum 0 and π. In the Ogata–Shiba factorisation the J → 0⁺ label ring of a hard-core chain
is twisted by the charge momentum [recalled]. At fixed L with J_s ≪ t/L, the charge sector therefore fixes the
label momentum. Which sector is selected depends on N parity and statistics, which I have not derived. The
unrestricted PBC ring is then **not** the J → 0⁺ limit of rods or t-J at finite N. The relevant restricted
thresholds differ from the table's by factors of 0.75–3.5, or vanish. The balanced content's ring ground state
already has K = π at n = 4, N = 12. The README lists "no flux or momentum resolution" as a limit but does not say
that it moves the numbers by O(1).

**(e) d = 7/8 families.** In the cited material the d = 7/8 constructions get their growing c from Fermi points
of a conserved payload band ([d7_all_n](../../d7_all_n_20261129/README.md): "two Fermi pockets belong to one
band"; [d8_chiral_stability velocity_scaling](../../d8_chiral_stability_20261211/velocity_scaling/README.md):
"payload number is conserved"). They do not get it from n separately conserved label species with SU(n) exchange
[read]. Nothing here shows that PR8's species-selection criterion applies to them. The header sentence is an
unsupported transfer.

## A3. n = 2 (claim 3: weakened)

[proved, here] H = Σ P = Σ (1 − 2Π_s), where Π_s = 1/4 − S·S is the bond singlet projector. On a bond,
Π_s ≤ n↓_i + n↓_{i+1} as operators (Π_s is supported on the n↓-sum = 1 subspace). Summing over the N ring bonds
gives N − E_k ≤ 4k for every sector with k down spins. Therefore Dc = max_k (N − E_k)/k ≤ 4 for every N. Equality
needs the one-magnon state at momentum π, E_1 = N − 2 + 2cos q with q = π. That momentum exists only for even N.
For odd N the run gives Dc = 2 + 2cos(π/N) (k = 1 attains the maximum): 3.618, 3.802, 3.879, 3.919 and 3.942 at
N = 5, 7, 9, 11, 13 (`species-adv-A`, `ring_n2_odd.jsonl`). The open chain at N = 12 gives 3.93. "Exact for all N"
should therefore read "exact for every even N on the ring". The thermodynamic value 4 is the saturation field. The
"[recalled]" tag can become [proved] for the ring bound.

## A4. Dc = 0 at (6,10), (7,12) (claim 4: stands, scope)

The dominance argument is correct. Write Σ ε_a(p_a − λ_a) by Abel summation as
Σ_k (ε_k − ε_{k+1})(P_k − Λ_k) + ε_n·0 ≥ 0 when p ≼ λ and ε is non-decreasing. Strictness holds for Dc_one
(ε·λ = 0 < D p_n) and for strictly increasing spreads. Other contents are gapped at D = 0 and cannot intervene for
small D. The identification of the ground multiplet is numerical: degeneracy to 2e-14, reproduced here to 1e-14.
The tag should read "[numerical identification + proved implication]". The effect belongs to the untwisted PBC
ring. On the open chain the (6,10) ground content is (2,2,2,2,1,1) alone and Dc = 13.65/5.48. In the K = π ring
sector it is 21.41. It is a finite-size boundary effect, not a property of the species-selection tolerance.

## A5. Answer 3 "first order, single step" (claim 6: broken)

The ground-content path along each direction (`adv_path.out`) shows a staircase in most commensurate cases.
n = 3, N = 15, lin: (5,5,5) → (6,5,4) → (7,5,3) → (8,6,1) → (9,6,0). n = 3, N = 18, one raised:
(6,6,6) → (7,6,5) → (7,7,4) → (8,8,2) → (9,9,0). n = 4, N = 16, lin: (4,4,4,4) → (5,5,3,3) → (6,4,4,2) → (6,6,4,0).
Single-step drops occur only for Dc_one at (4,12), (5,10) and (5,15), and at small N. The raised species empties
gradually in steps of 1–2 particles, as in the n = 2 saturation transition, which is continuous. The data do not
support "first order".

## A6. Smaller wording points

* "Parity in m is still a 20–40 % effect": n = 4 Dc_one goes 7.93 → 16.06 between N = 12 and 16 (factor 2).
* "Defensible statement" should name the boundary condition (untwisted PBC ring) in its tag line, because A2(d)
  shows that the numbers are boundary-condition dependent at O(1).

## Proposed corrected wording (applied in ../README.md, marked "(corrected after adversary)")

1. n = 2: "exact for every even N on the ring [proved: N − E_k ≤ 4k from Π_s ≤ n↓_i + n↓_{i+1}]; for odd N the
   ring gives 2 + 2cos(π/N) < 4, and the open chain at N = 12 gives 3.93."
2. Answer 3: replace "first order … single step" with the staircase statement of A5.
3. Consequences: "Dc_one is not the worst spread. Over all spreads (exact LP) the commensurate PBC lower envelope
   at N/n ≥ 3 is still 7.9 J_s/n² (n = 4, N = 12). It is lower than Dc_one at n = 4, N = 16 (12.3) and for two
   raised species at n = 5, 6 with N/n = 2 (9.7, 10.3). Fixing the label-ring momentum (K = 0: 6.0 at n = 4,
   N = 12; K = π: 0 at n = 5, N = 10) or opening the chain changes thresholds by O(1). ≈ 8 J_s/n² is therefore a
   PBC finite-size envelope, not a safe design value."
4. Dc = 0: scope it to the untwisted PBC ring and state the OBC value. Change the tag.
5. Header: d = 7/8 transfer marked as not established.
