# vertices: the complete order-g⁴ logical interaction of the eight-state family, n = 2…6

December 11, 2026. Sal Pace (salpace), with Claude Opus 5.5 (agent "vertices" of the d8_fragility team)
doing the computation and write-up. **Status: [exact] for n ≤ 4, [exact enclosure] for n = 5, 6 (arb
ball arithmetic, rigorous error radii); structural readings tagged [heuristic].** Not yet checked by the
team adversary.

Question. In the prescribed wall sector the eight-state family has a logical model of n fermion orbitals
per cell: a band at order λ²g² = t¹² and interactions at λ²g⁴ = t¹⁴. Only the n = 2 member of
COEFFICIENT.md had its t¹⁴ term computed
([d8_rg_matching_20261211/numerics](../../d8_rg_matching_20261211/numerics/README.md)). What is the t¹⁴
interaction for n ≥ 3?

## Summary

1. **Computed** [exact]: the complete two-cell junction H4 = −(VRVRS)†R(VRVRS) on all 4ⁿ pinned payload
   states, decomposed into normal-ordered fermion monomials. It was computed for the COEFFICIENT.md member
   (n = 2: a=4, w=1/2, D=64, termination 1) and for the check_finite.py walk-1/8 members (a=4, w=1/8,
   D=4096, termination 0) at n = 2, 3, 4 and 5. **n = 6 was not completed:** 9 of its 13
   payload-number sectors finished, and the run was stopped for time and memory (see §6).
2. **Body count** [exact for n ≤ 4, enclosure for n = 5]. Only scalar, one-body and two-body terms appear:
   1/16/18 monomials at n = 2, 1/36/95 at n = 3, 1/64/308 at n = 4 and 1/100/765 at n = 5. There are **no
   three-body or higher terms**, even though walk signs (−1)^{n_j} could in principle generate them.
   [heuristic] This is consistent with four conversions per g⁴ history, each moving one payload fermion.
3. **The giant term recurs and becomes a hierarchy. It is entirely one-cell, on the right cell of each
   junction** [exact]. Every monomial with |coef| > 1·|T00| acts only on the right cell's orbitals. The
   right-cell operator is a "domain-wall" hierarchy. Its basis state with the first disagreement between
   R_j and R_{j+1} costs E_j:

   | member | \|T00\| (λ²g² units) | E_0/\|T00\| | E_1 | E_2 | E_3 | v_F/\|T00\| | E_0/v_F | E_{n−2}/v_F |
   |---|---:|---:|---:|---:|---:|---:|---:|---:|
   | coef_n2 | 5.487e-20 | 4.570e5 | – | – | – | 1.77e-4 | 2.6e9 | 2.6e9 |
   | wall_n2 | 2.389e-35 | 3.335e7 | – | – | – | 1.13e-6 | 3.0e13 | 3.0e13 |
   | wall_n3 | 1.420e-42 | 5.612e14 | 1.041e6 | – | – | 5.0e-13 | 1.1e27 | 2.1e18 |
   | wall_n4 | 8.439e-50 | 9.443e21 | 1.752e13 | 2.438e4 | – | 2.4e-19 | 3.9e40 | 1.0e23 |
   | wall_n5 | 5.015e-57 | 1.589e29 | 2.948e20 | 4.102e11 | 5.074e2 | 1.04e-25 | 1.5e54 | 4.9e27 |

   * In absolute units the tiers do not depend on n: E_0 = 7.9684e-28, E_1 = 1.4784e-36,
     E_2 = 2.0573e-45 and E_3 = 2.5448e-54, in units of λ²g⁴ times the bond energy unit, for every walk-1/8
     member. |T00| falls by about 5.9e-8 per added bit. So **E_0/|T00| grows by about 1.7e7 per bit**,
     while the lowest tier E_{n−2}/|T00| falls by about 0.02 per bit.
   * The tier-0 term is W(n_R0 + n_R1 − 2 n_R0 n_R1) with W = E_0. It acts on the two right-cell bits
     next to the junction wall. At n = 2 these two bits are the whole cell, which is why the n = 2 term was
     read as an "odd cell parity" term. For n ≥ 3 it is **not** the cell parity: it is the XOR of R0 and R1.
   * Tiers j ≥ 1 also carry an in-cell hopping c†_{R_j}c_{R_{j+1}} + h.c. of size E_j/2 (n = 3: 5.21e5;
     n = 5: 1.47e20) and correlated hoppings of the same size. Tier 0 has none (−0.059 at n = 3).
   * The lowest right-cell eigenvalues, in |T00| units, are as follows. n = 2: −96, 0. n = 3: −97, 0.
     n = 4: −1.14e6, −1.03e6, 0, 2.4e4. n = 5: 0, 507, then 1e12. These are the all-equal-bit states.
     Their small parts are not monotone in n.
4. **Everything that crosses the junction is small and the same for every n in units of |T00|** [exact].
   The largest cross-cell terms are c†_{L0}c_{R0} + h.c. = −0.1256 (n = 2: −0.1256; n = 5: −0.1258), then
   n_{L0}n_{R0} = +0.1177 and c†_{L0}c_{R1}-type terms of 2e-4. The left-cell part is at most 0.055
   (n_{L0}). Relative to the band hopping (|T00| = 1) these are O(0.1)·t² corrections. Relative to v_F
   they are 0.13/v_F: 7e5 (wall n = 2), 2.5e11 (n = 3), 5e17 (n = 4) and 1.2e24 (n = 5).
5. **Fermi points** [numerical, mpmath 80 digits]. Every Fermi point lies on orbital n−1, with weight
   1 − O(10⁻⁶) (`summary.json`). The giant tier-0 term acts on orbitals 0 and 1. The tier that touches the
   Fermi orbital is E_{n−2}. [heuristic] A naive window for treating t²H4 as a perturbation of the free
   band is t ≪ (v_F/E)^{1/2}. With E = E_0 this gives 2e-5 (coef_n2), 1.8e-7 (wall_n2), 3e-14 (n = 3),
   5e-21 (n = 4) and 8e-28 (n = 5). Using only the Fermi-orbital tier E_{n−2}, it gives 7e-10 (n = 3),
   3e-12 (n = 4) and 1.4e-14 (n = 5). Either way the window closes super-exponentially in n. The reason is
   that the interaction comes from short excursions next to the wall, whereas the band requires the
   carrier to traverse the whole cell. Whether these one-cell terms actually change c depends on the
   occupations of the deep orbitals 0…n−2 (they enter through Hartree shifts of the Fermi orbital). That
   projection is the rg teammate's task.

## What is and is not included

* **Included:** all of order λ²g⁴, i.e. every history of one wall pair with four conversions, where the
  conversions may fall in either cell. The same-cell (one-cell) terms are **part of the junction
  matrix**: they are its left-only and right-only monomials. The lattice model is
  H/(t¹²|T00|) = Σ_x[c_x†Tc_{x+1} + h.c.] + uN (+ chiral term) + t² Σ_x H4(x, x+1). Each cell therefore
  receives the right-cell part of H4(x−1, x) and the left-cell part of H4(x, x+1). No other λ²g⁴
  process exists in the pinned sector. Odd orders in g vanish exactly (checked at g¹ and g³).
* **Not included:** the λ³ = t¹⁵ remainder of NORMAL_FORM.md (eq. 2: λ³ + √(λ/U) terms, "three-port"),
  and t¹⁶ and higher. These are different processes (a third wall action, defect mixing), not more
  conversions of one pair, and this code does not compute them.
  [heuristic] At g⁰ the data are frozen and the one-carrier graph is a tree, so walk signs gauge away.
  This argument makes λ³g⁰ corrections inside the pinned two-cell block payload-independent as long as
  they are single-pair processes with modified diagonals. Processes that transfer a carrier across the
  wall make loops, and the argument does not cover them. **The payload dependence of t¹⁵ remains
  uncomputed, including at n = 2.**

## Validation

* `extract.py coef_n2` reproduces `d8_rg_matching_20261211/numerics/model_n2.json`. It has the same 35
  monomials, with coefficients equal to 2.2e-16 relative (float rounding of the same rationals).
  [exact]
* Every exact run asserts g⁰ = k₀I, g¹ = 0, g² = k₂I + Fock lift of T and g³ = 0 against the
  independent scalar-tree formula (tree_prediction). This holds for all 4ⁿ × 4ⁿ entries. [exact]
* `xcheck.py` is an independent code. It enumerates words of the literal chain P|M bulk|P|M bulk|P by
  breadth-first search and applies the 64×64 bond on every bond. It does not use the species/data blocks
  or the walk-gauge bookkeeping.
  - `--exact` finds the components of K0 by graph search and solves each one in rational arithmetic. The
    resulting H4 is **identical** to junction.py at n = 2 and n = 3 (`log_xcheck_wall_n3.txt`). [exact]
  - Float64 sparse LU, with **finite differences in g** (g = 1e-2, 5e-3, 2.5e-3, Richardson), was applied
    to the 144 off-diagonal entries of the n = 3 matrix that have no g² part. They agree with the exact
    result to 1.8e-10. Diagonal differences (connected parts) agree to 1.2e-7. The R0↔R1 hopping
    (−0.059|T00|) cannot be resolved in float64: it is a cancellation of 10⁻¹⁶ relative to the tier-0
    terms. This is a warning for anyone who rebuilds H4 in floating point. [numerical]
* The arb route (1024 bits) agrees with the exact rationals to all 25 printed digits at n = 3 and n = 4.
  At n = 5 the maximum entry radius is 3e-325 λ², against entries of order 1e-57 or more. [exact enclosure]
* The Fermi data reproduce `c_numerics_20261211/effective_d8` Table 1: v = 1.82e-4, 1.13e-6, 5.24e-13,
  2.41e-19 and 1.06e-25, with 4, 4, 6, 4 and 6 points.

## Model files (for the rg teammate)

`model_n2.json` is the COEFFICIENT.md member, which keeps the old file's meaning. `model_n{3,4,5}.json`
are the walk-1/8 members. `model_wall_n2.json` is the walk-1/8 n = 2 member (same family as n ≥ 3). The
fields are as follows.

* `T_over_absT00` (and `_str`, 25 digits): T/|T00|. The hopping is c_{x,i}† T_ij c_{x+1,j} + h.c.
* `u_over_absT00`, `chi_over_absT00`: walk-1/8 members have u = −e/|T00| with e = D^{−2(n+2)}10^{−(7n+6)},
  and χ = 0. coef_n2 has u = 1e-6 and χ = 1.01e-6, with the chiral term iχ Σ_j(c†_{x,j}c_{x,j+1} − h.c.).
* `H4_normal_ordered_over_absT00` (and `_str`): a list of [S, Sp, coef] = coef · c†_{S0}…c†_{S_{k−1}}
  c_{Sp_{k−1}}…c_{Sp_0}. Mode p < n is (cell x, orbital p) and p ≥ n is (cell x+1, orbital p−n). The JW
  order is L0…L_{n−1}R0…R_{n−1}, exactly as in model.py of d8_rg_matching. The scalar is the [], []
  entry. Units: |T00|. The physical energy is t¹²|T00| × (band + t²·H4).
* `body_counts`, `precision`, `H4_symmetric`. For n ≤ 3, `H4_over_absT00` is the dense matrix.
* `summary.json` holds the Fermi points (k, v, orbital weights), tiers, right-cell eigenvalues and the
  left/cross maxima.

## Cost

Wall-clock times on the shared 4-core box are as follows. With exact rationals the original
per-block-pair inverses ran out of memory at n = 4. One exact Kronecker inverse is valid for all blocks
because every block is diag(s)·H0·diag(s), the walk gauge on a tree, and this is checked exactly.

| n | words/cell | exact | arb 1024 bit | RSS observed |
|---:|---:|---:|---:|---:|
| 2 | 128 | 1 s | <1 s | – |
| 3 | 320 | 9 s | 2 s | – |
| 4 | 768 | 81 s | 23 s | 1.5 GB (exact) |
| 5 | 1792 | (old per-pair code reached 4.4 GB in stage 1; aborted) | 206 s | not measured |
| 6 | 4096 | – | not completed: the full run reached 3.3 GB in stage 1; by sector: N=3 took 61 s, N=4 244 s and N=9 112 s, at 4.2–4.4 GB RSS each; sectors 5–8 were not run (§6) | – |

Cost grows by about ×5–9 per bit. The limiting resource is the sparse word vectors (about 1.2M words at
n = 5).

## 6. n = 6

`sector_run.py wall_n6 1024` computes H4 one payload-number sector at a time and writes
`sectors_wall_n6/N*.json`, which is git-ignored and regenerable. Then
`extract.py wall_n6 --prec=1024 --sectors` assembles and decomposes. **Status: not finished.** Sectors
N = 0–4 and 9–12 finished. Sector 4 took 244 s and sector 9 took 112 s, at 4.2–4.4 GB RSS, on a shared
and loaded box. Sectors 5–8 (792, 924, 792 and 495 payload states) were not run. Extrapolated from the
sector timings, they need about 30 CPU-minutes and about 5–6 GB peak each. A machine with more memory, or a Typhon job with 8 GB, would finish it. [heuristic] From the
n = 3–5 laws, n = 6 should give E_0/|T00| ≈ 2.7e36 and E_4/|T00| ≈ 10, with v_F ≈ 4.5e-32.

## Reproduction

From this folder, with `OMP_NUM_THREADS=1`:

```sh
python3 extract.py coef_n2; python3 extract.py wall_n2; python3 extract.py wall_n3; python3 extract.py wall_n4
python3 extract.py wall_n5 --prec=1024 && mv model_wall_n5_arb.json model_wall_n5.json
python3 sector_run.py wall_n6 1024 && python3 extract.py wall_n6 --prec=1024 --sectors
python3 xcheck.py wall_n3 --exact --detail      # independent literal-chain check (~2 min)
python3 analyze.py coef_n2 wall_n2 wall_n3 wall_n4 wall_n5; python3 fermi_weights.py ...; python3 tiers.py ...
python3 cellblocks.py model_wall_n4.json       # one-cell operators and cross terms
```

Files: `junction.py` (generalised coefficient_check.py; exact or arb), `decompose.py` (triangular exact
monomial decomposition, tested against extract_model.py's dense basis), `extract.py`, `sector_run.py`,
`xcheck.py`, `analyze.py`, `fermi_weights.py`, `tiers.py`, `cellblocks.py`.
