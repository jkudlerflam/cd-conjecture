Status: WIP (numerics workstream, Claude Opus 5.5, 2026-12-11). Nothing here has had human review.

# d = 4 nearest-neighbour numerics: tooling, calibration, candidate scores

Central charge throughout: the Virasoro c of the (assumed unitary, compact) infrared CFT. All results are
[numerical] on finite rings or finite bond dimension unless tagged otherwise. Author: Claude Opus 5.5 (numerics agent of
the d4 team), no other person has rerun anything.

## 1. Tools (`tools/`)

* `ed.py` — matrix-free momentum-sector ED on periodic rings for any d and any d²×d² bond (numba).
  `Sector`: full d^L map, optional single U(1) (d=4: L ≤ 12; L=11 ≈ 3.8e5 states/sector ≈ 40 s; L=12 ≈ 1.4e6,
  2.5 min to >20 min per sector depending on degeneracies). `SectorQ`: several U(1) charges, no d^L map,
  representatives enumerated by DFS (for dilute sectors of marker/wall candidates).
  Both checked against dense full ED for random complex bonds (d=2,3,4; ≤ 2e-13; `tests.py`).
* `edscan.py MODEL L... [--Q half|all|q] [--ks ...] [--period p]` — low spectrum in all momentum sectors, Casimir c,
  velocities, tower x = (E−E0)L/(2πv). MODEL is a calibration name (`models.py`) or a candidate file with `bond()`.
* `entring.py` — ring ground-state entanglement S(ℓ) from ED, chord fit S = (c/3) ln[(L/π) sin(πℓ/L)] + b, ℓ ≥ 2.
* `dmrg.py`, `fes.py` — TeNPy 1.1.1 iDMRG finite-entanglement scaling S vs ln ξ (any bond, optional multi-U(1)
  charges), and finite DMRG. On-site parts of the bond are separated before the SVD split.
* `models.py` — calibration bonds (site = two qubits A,B where relevant).

Scripts at top level regenerate data: `run_calib_ed.sh`, `run_calib_ent.sh`, `run_calib_fes.sh`,
`cand_walls_cluster.py`, `cand_walls_fes.py`. Data in `data/`.

## 2. Estimators and calibration

Estimators.
* **C1 Casimir** (ED rings): c·v from e(L) = E0/L between two sizes in the same residue class (period p),
  `cv = 6 (e(L1) − e(L2)) / (π (1/L2² − 1/L1²))`. Divided by v1 = L ΔE(k0 ± 2π/L)/2π (lowest level one momentum
  step from the ground state, same U(1) sector; assumes it is a current/stress descendant, x=1) → c_cas, or by
  v2 = first descendant gap of the lowest excitation → c_cas2.
* **C2 ring entanglement** (ED, L ≤ 12): chord fit. Velocity-independent.
* **C3 FES** (iDMRG): 6 × slope of S vs ln ξ. Velocity-independent, boundary-free.

Calibration [numerical]:

| model (exact c) | C1 c_cas (sizes) | C1 c_cas2 | C2 chord (L) | C3 FES | notes |
|---|---|---|---|---|---|
| SU(4) ULS swap chain (3) | 3.18 (8,12) | fails | 3.74 (8), 3.51 (12) | pending | needs L ≡ 0 mod 4 (k0 = 0/π alternates); v1 = 1.561 vs π/2; log corrections |
| two XX legs, v=2,2 (2) | 2.12 (6,10) | 2.23 | 2.08 (10) | ~2.1 (χ ≤ 48, prelim.) | p = 4 (free-fermion shell effects), odd L: degenerate GS |
| two XX legs, v=2,0.6 (2) | **4.60** (6,10) | 4.84 | 2.08 (10) | pending | C1 measures Σ c_a v_a / v_min: cv = 2.72 vs exact 2.6 |
| XX ⊗ spectator in a field (1) | 1.06 (6,10) | 1.12 | 1.04 (10) | pending | |
| Ising ⊗ Ising (1) | 0.91 (9,10) | 1.02 | 1.006 (10) | pending | v1 picks L₋₁σ (x = 9/8): biased; v2 correct |
| Heisenberg ladder, gapped (0) | ±0.4–0.6, sign alternating | | 0.74 (8), 0.60 (10) | pending | L·gap grows (3.8 → 5.3): diagnostic for a gap |
| spin-1 AKLT + inert 4th state (0) | 0.00 | | 0.15 (8), 0.10 (10) | pending | exact frustration-free energy |

Failure modes seen so far:
1. Multiple velocities: C1 returns Σ c_a v_a / v, with v whichever mode sits lowest at Δk = 2π/L. With v_B/v_A = 0.3,
   c=2 reads 4.6. C2/C3 are unaffected. **A family whose c grows through modes with small velocities cannot be
   scored by C1 alone**; report c·v from C1 and c from C2/C3.
2. Commensurability: SU(4) needs L ≡ 0 mod 4, free-fermion chains need L ≡ 2 mod 4, odd L can give degenerate
   ground states (C1 then meaningless). With L ≤ 12 this leaves two usable sizes.
3. Velocity from the lowest Δk = 2π/L level is biased whenever a low primary has a spin-1 descendant (Ising: +12%).
4. Small rings overestimate c in C2 for large c (SU(4): 3.5–3.7 at L ≤ 12).
5. Gapped chains with ξ ~ 3–5 sites read C2 ≈ 0.6, C1 ±0.5 at L ≤ 10: below c ≈ 1 nothing is resolved by ED alone;
   use L·gap growth.
6. iDMRG (TeNPy) started from a random complex product state got trapped in high-energy states (Ising², e = −0.16
   or −2.06 vs exact −2.546) for 200 sweeps. Basis product starts converge. `idmrg_scan` now tries basis product
   states and keeps the lowest; every FES fit drops χ whose energy lies above a smaller χ.

## 3. Candidates (`../candidates/*.py`)

### walls_ab_pair_d4 (constructions_walls; declared CONTROL, expected c ∈ {1,2})

[numerical] **The walls do not stay apart at finite wall density: they bind into one carrier cluster.**
Ring ED in the fixed sector (N_c, N_f), all momenta (`cand_walls_cluster.py`, output `data/cand/walls_cluster.txt`):
with two walls (N_c = 4) the ground state has weight 0.988 (L=8) and 0.989 (L=10) on configurations where all
four carriers are contiguous (ABAB...). Also 0.94–0.95 at V = 2 and 0.999 at w = g = 0.1.
Reason (classical, [derived]): the bond gives −V to both AB and BA, so a second wall touching the first gains one more
−V contact (ABAB has three −V bonds, two separate AB walls have two). The intended single-wall sanity check (N_c = 2)
cannot see this. Consequences: at default couplings the fixed-density state is phase-separated (carrier domain +
data domain), not a wall lattice; iDMRG at one wall per 6 sites does not converge (energies jump between χ). A
repulsion between neighbouring walls (e.g. no −V on BA, or +V' on BA) is needed before any c is meaningful.
c: not scored.

### quantum_residue_ladder (constructions_quantum; declared CONTROL)

Pending (ED L = 6–8, dynamics at scale r⁶ ≈ 7e-4 against blockade 1: Lanczos convergence is slow because the low
spectrum is extremely clustered).

## 4. c > 3 at d = 4 (Latorre–Sierra bound c ≤ 3)

[derived, exact] For any two qubit chains with bonds h_A, h_B, the d=4 bond h_A ⊗ 1 + 1 ⊗ h_B (site = (A,B))
is a translation-invariant NN chain on (C⁴)^⊗L with spectrum E_A + E_B, so its infrared CFT is the product and
c = c_A + c_B. Hence **every d=2 chain with c > 3/2 gives a d=4 chain with c > 3**; two copies of the STATUS item-1
phase-1.53 bond (c = 2 under the assumptions of REPORT §9.224) give c = 4 at d = 4. This is a corollary, not new
evidence: it inherits every assumption of the d=2 claim, and it is no stronger than it. Weak inter-leg couplings
are not controlled numerically here (see below).
