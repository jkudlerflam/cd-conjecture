# Many-body effect of a derived-type label exchange at the same order as K_m

Claude Opus 5.5 for Sal Pace, 2026-12-11. Part of [the midrange-labels study](../README.md). Tags: **[proved]**
means a complete argument is given here; **[numerical]** means exact diagonalisation (ED) with the scripts below;
**[heuristic]** means an interpretation. Sizes: at most N=10 particles (q=1, L=80) and N=10 (q=3, L=60), so the
gapless/gapped calls below are finite-size statements unless tagged [proved].

**Subsequent results.** The [period-four proof](../../qubit_exchange_threshold_20261218/README.md)
and [period-three proof](../../qubit_exchange_threshold_20261218/THREE.md)
give exact many-particle and fixed-density binding thresholds for
the unretuned model with common exchange phase, including pure long
or pure short exchange. The upper trials allow spatial separation.
The finite-size phase diagnostics below are separate.

## Model

`model.py`: the leading constrained model K_m of
[DERIVATION.md §1](../../qubit_resonant_liquids_20261116/DERIVATION.md) plus 2tN (threshold μ6=−2t), on rings L=mM,
plus the **derived** exchange process of
[EXCHANGE.md](../../qubit_mobile_labels_20261210/exchange_order/EXCHANGE.md) with a free amplitude:

* q=1 (m=4, t=1): −J·[{x,x+5}→{x+1,x+8}] − J·[{x,x+5}→{x−3,x+4}] + h.c. (gap 5 ↔ 7, centre of mass ±4).
* q=3 (m=3, t=128/3): −J·[{x,x+5}→{x+2,x+9}] − J·[{x,x+5}→{x−4,x+3}] − Js·[{x,x+5}→{x−1,x+6}] + h.c.
  The short move conserves the centre of mass. Js/J ∈ {1, 0, −1} (and ±0.5, ±2 for two bodies) was scanned.
* The derived ε⁸ amplitude −t corresponds to J=+t. All J below are in units of t. A move is kept iff the final
  configuration is allowed. Sectors: residue composition (N_0..N_{m−1}) × T^m momentum K (index k, P=L/m).

Checks (`tests.py` → `tests.json`) [numerical]: at J=0 the union of sectors reproduces the independent `leading.py`
spectra (≤2e-12); at J≠0 it reproduces a brute-force real-space ED with an independently coded exchange (≤2e-12), for
q=1 L=16–24 and q=3 L=15–21. The run in `stiff.py` reproduces the J→−J energy difference as a π twist (0.3016 both ways).

## 1. Like-label preference and J_c

**Sign and phase of J [proved].** Let Φ(w) count the ordered pairs (i<j) of the residue word with w_j=w_i−1 (q=1) or
w_j=w_i+1 (q=3). Every derived forward move (gap 5→7, long or short) transposes two adjacent letters and raises Φ by
exactly 1. Hops by m change the word only at the cut. So U=e^{iφΦ} maps J→Je^{iφ} (with Js→Jse^{iφ}) and adds a twist
e^{iφ(N_{a+1}−N_{a−1})} (q=1) or e^{iφ(N_{a−1}−N_{a+1})} (q=3) to species a crossing the cut. Bulk properties do not
depend on the common phase of (J, Js). **The relative sign of Js and J is physical** (see the q=3 numbers). Finite
rings differ by the twist, and the twist is used below as a label-stiffness probe.

**Grand canonical at the threshold μ6=−2t.** Every single-residue state at every N has E=0 (DERIVATION §1), so the
like-label ferromagnet is lost as soon as any mixed cluster has E<0.

* **[proved] Two-body threshold.** At total momentum K=0 the unlike pair is two half-lines (one per cyclic order)
  joined at their ends (gap 5, gap 7) by one link λ. A zero-energy state that is constant on both half-lines exists
  exactly when
  * q=1: 4J² = (2+V5)(2+V7), i.e. with V5=10/3, V7=0 (K-form potentials): **J_b = √(8/3) = 1.63299 t**;
  * q=3: (2J+Js)² = (2t+V7)(4t+V5−4t²/(2t+V8)), with V5=V7=0 and V8=8: **|2J+Js| = √(152/35) t = 2.0840 t**.

  At K=π (q=3 only) the relative hopping vanishes and the condition is |2J−Js| ≥ 4t (q=1 has no binding at K=π,
  because the link is ∝cos(K/2)).
* **[numerical] Check (`twobody.py` → `twobody.json`, L=96–768, all K at L=192).**
  * q=1: J_b(L) = 1.6387, 1.6357, 1.6343, 1.6336, which tends to 1.6330.
  * q=3: J_b = 1.0420 (Js=0), 0.6947 (Js=J), 1.3333 (Js=−J, at K=π), 0.8337 (Js=J/2), 1.3895 (Js=−J/2),
    0.5211 (Js=2J), 1.0000 (Js=−2J, at K=π).

  So the q=3 threshold is J_b = t·min(2.084/|2+ρ|, 4/|2−ρ|) with ρ=Js/J. J<0 gives the same values up to the ring
  twist (1.680 vs 1.636 at L=192).
* **[numerical] No larger cluster binds first (`gc.py`, K∈{0,1}).**
  * N=3 at L=96 binds at 1.663 (q=1) and 0.704 (q=3, Js=J).
  * N=4 at L=72 binds at 1.717 and 0.729.

  These are all above the pair value. **Grand-canonical J_c = J_b.**
* **[numerical] The α detuning (`gcalpha.py`, full P4 with all N, real-space ED, L=24).** The α detuning is the
  same-residue facilitated creation plus d|α|²D_m. With it the J=0 kernel is the vacuum plus the W states (E0=0 to
  1e-14, as proved in DERIVATION §3). The GC threshold moves only from 1.667 to 1.641 (q=1, |g|/t=0→2) and from 0.696
  to 0.693 (q=3). α neither protects nor removes the like-label preference: it acts only within a residue.

**Canonical, fixed density (`jc.py`; all compositions for L≤48 and ≤36, then ≤2 minority labels, which still contain
the winner).** E_mixed is compared with the exact single-residue E=0.

| branch | L | J_c(L)/t | winner |
|---|---|---|---|
| q=1, ν=1/8 | 16, 24, 32, 40, 48, 56, 64 | 1.708, 1.969, 2.030, 2.037, 2.029, 2.015, 2.000 | one minority label (0,0,1,N−1), K=0 |
| q=3, ν=1/6, Js=J | 18, 24, 30, 36, 42, 48, 54 | 1.296, 1.180, 1.135, 1.096, 1.062, 1.033, 1.007 | one minority (0,1,N−1) |
| q=3, Js=0 | 18 … 54 | 2.046, 1.661, 1.656, 1.613, 1.578, 1.545, 1.515 | one minority (two-minority at L=24) |
| q=3, Js=−J | 18 … 54 | 2.342, 1.474, 1.763, 1.604, 1.613, 1.554, 1.539 | one minority, K near π for L≥42 |
| q=1, J<0 | 16, 24, 32, 40 | 2.83, 2.57, 2.05, 2.26 | twisted rings; bulk equal by the gauge |

[numerical] J_c(L) decreases slowly toward J_b. A fit J_c = a + b/L on the last three sizes gives a ≈ 1.9 (q=1) and
≈ 0.8 (q=3, Js=J). That fit is not reliable.

**[heuristic]** The single minority binds to a majority neighbour into an unlike pair, and its blocking cost falls as
1/L. So the thermodynamic J_c(ν) lies between J_b and these extrapolations:

* q=1, ν=1/8: 1.63 ≤ J_c ≲ 1.95;
* q=3, Js=J, ν=1/6: 0.69 ≤ J_c ≲ 0.85.

## 2. The mixed regime: what the derived exchange produces

[numerical] Above J_c the ground state is **not** a multi-residue label liquid. On both branches and for every Js/J
the ground composition becomes **two adjacent-difference residues, balanced**: q=1 (0,0,n,n) for J ≥ 2.5–3, q=3
(0,n,n). Odd N takes the nearest composition. Compositions with a third residue (a different "pair type") cost a gap
that does not close:

* q=1, J=8: Δ = 1.24, 1.12, 1.10 at L=32, 48, 64;
* q=1, J=4: 1.16, 0.80, 0.72.

[heuristic] The derived exchange binds unlike labels into gap-5/7 resonating pairs. It does not mix all m residues.

q=1 diagnostics in the (n,n) ground sector (`mixed.py`, `targeted.py`, `stiff.py`, `ent.py`) [numerical]:

| quantity | J=3 | J=4 | J=6 | J=8 |
|---|---|---|---|---|
| charge, L·Δ(K=1), L=32/48/64/80 | – /87/–/87 | 114/115/113/111 | 157/155/–/146 | 199/197/191/187 |
| imbalance (n−1,n+1), L·Δ, L=32/48/64/80 | 29/27/–/26 | 67/68/70/71 | 147/164/–/196 | 232/270/308/347 → Δ∞≈2.4 (a+b/L) |
| spin twist θ=π/2, L·ΔE, L=32/48/64 | 22.2/21.4/21.1 | 20.8/18.7/17.4 | 16.6/11.5/8.2 | 13.2/7.0/3.8 |
| K=π (2k_F) level, L·Δ, L=32/48/64 | – | 132/134/134 | 195/198/– | 258/262/264 |

Reading of the table:

* The charge mode is linear: L·Δ is constant within 3–6% over L=32–80.
* The K=π level is ∝1/L. There is **no period-2 crystal** on q=1.
* At **J ≈ 3–4** the label-imbalance energy and the spin-twist energy both scale as 1/L. E(ΔS=2)/E(ΔS=1) is 3.2–3.4,
  where a Luttinger liquid gives 4 and independent blocked minorities give 2. This is **consistent with a gapless
  two-residue label mode on top of the charge mode (a c=2 candidate using 2 of the 4 residues)**. A small gap
  (a + b/L fit at J=4: Δ∞≈0.09) cannot be excluded.
* At **J ≳ 6** the imbalance gap is finite (Δ∞≈2.4 at J=8) and the spin-twist energy decays exponentially
  (ξ≈25 sites at J=8). This is **pair-locked: labels gapped, at most the c=1 charge mode of the pairs**.

q=3 (Js=J, L=24/36/48/60) [numerical, undecided]:

* The charge K=1 level gives L·Δ = 817/855/813/768.
* At J=8 the imbalance gives L·Δ = 316/274/254/242 and the spin twist gives L·ΔE = 275/195/157. Both still fall and
  do not settle.
* The K=π level falls faster than 1/L, roughly L^{−1.3…−1.5}, for J=3–8 (J=8: Δ = 17.2, 9.2, 5.9, 4.3 t). This trend
  points toward the period-2 two-residue order seen with the phenomenological exchange
  ([NUMERICS.md](../../qubit_mobile_labels_20261210/effective_numerics/NUMERICS.md)), but it is far slower than that
  exponential collapse. **The sizes are too small to decide between a quasi-ordered two-component liquid and a locked
  period-2 crystal.**
* Js=0 and Js=−J show strong even/odd effects and no K=π softening at L≤42.

**Entanglement (`ent.py`, half ring, K=0, fixed composition) [numerical, not a c claim].**

* *Calibration.* The single-residue sector with the like attraction removed (coarse free fermions, c=1) gives 3·dS/dlnL
  = 0.98 over L=32, 48, 64. With half of it removed (interacting, c=1) the value is 0.98.
* *Mixed state, same sizes.* The (n,n) ground states give 2.33 (J=3), 2.47 (J=4), 2.66 (J=6) and 2.64 (J=8).
* *Why this is not a c estimate.* The value grows exactly where the spectral data show the label gap opening. So the
  excess over 1 is dominated by fixed-N label-counting entropy with ≤8 particles. Do not read it as c.
* *Uncertainty.* At least ±1 on any c inferred from these fits.

## 3. Detunings and the like-label preference

`detune.py` computes Δ_like(J) = min_mixed E0 − min_single E0 at fixed density, together with J_c.

* **[numerical] A pure D_m shift does not remove the preference.** This is the like-pair repulsion +u·t·D_m, the
  diagonal part of α. At J=0, Δ_like stays positive (q=1 L=40: 1.26, 1.33, 1.36, 1.30, 0.91 for u=0, 0.5, 1, 2, 4;
  q=3 L=36: 1.18–1.66 for u ≤ 2). The single-residue energy rises, but the minority still pays blocking. J_c falls only
  moderately, e.g. q=1 L=40: 2.04 → 1.60 (u=1) → 0.72 (u=4); q=3 L=36: 1.10 → 0.91 (u=1).
* **[numerical] The full α term** leaves the GC threshold unchanged to 2% (section 1).
* **[proved, two-body] The required contact detuning.** The dilute preference is lost iff the two-body condition of
  section 1 holds. At J=0 that needs 2+V5 ≤ 0 or 2+V7 ≤ 0 at q=1, i.e. an unlike contact at least as attractive as the
  like contact V4=−2. At q=3 it needs 2t+V7 ≤ 0, or 4t+V5−4t²/(2t+V8) ≤ 0. Moving the Laplacian-form unlike
  potentials a fraction s toward the like value (q=1: V5→10/3−16s/3, V7→−2s, V6 irrelevant for the winner; q=3:
  V5,V7→−2ts, G8→8(1−s)) gives J_b(s) = (1−s)J_b(0) exactly at q=1.
* **[numerical] Fixed density.**

  | | s=0 | 0.25 | 0.5 | 0.75 | 0.9 | 1 |
  |---|---|---|---|---|---|---|
  | q=1, L=40, J_c | 2.04 | 1.55 | 1.05 | 0.54 | 0.23 | 0 |
  | q=3, L=36, J_c | 1.10 | 0.83 | 0.56 | 0.29 | 0.12 | 0 |

  So J_c ≈ (1−s)J_c(0). At s=1 every residue word is degenerate at J=0 (H = Laplacian + like-type contacts). Only the
  gap-5 and gap-7 shifts matter on q=1 ("flat57" equals "flat"). Overshooting (s=1.5) makes mixed contacts preferred
  already at J=0.
* **[proved for K_m+2tN ≥ 0 / heuristic for the phase] μ6.** Below threshold the like sector empties (vacuum), and
  mixed pairs survive only if their binding energy exceeds 2|δμ|. Above threshold the densest packing wins: gap m, so
  single-residue. μ6 therefore never makes a finite-density mixed phase without J > J_b.
* **τ** (one-body T1) was not rerun. It changes residues directly, which is valley splitting, and gave classical
  residue order in [NUMERICS.md](../../qubit_mobile_labels_20261210/effective_numerics/NUMERICS.md) §T8.

## Bottom line

1. **[proved/numerical] Thresholds.** With the derived process the like-label ferromagnet survives up to:

   | branch | grand canonical J_b | canonical J_c(L), ν fixed |
   |---|---|---|
   | q=1 | √(8/3) t = 1.633 t | ≈ 2.0 t at L ≤ 64, drifting down |
   | q=3, Js=J | 0.695 t | 1.01 t at L=54 |
   | q=3, Js=0 | 1.042 t | 1.52 t |
   | q=3, Js=−J | 1.333 t | 1.54 t |

   The sign of J is a gauge choice; the relative sign of Js and J is not. A sibling ε⁶ exchange of amplitude J≈t is
   therefore below threshold on q=1. On q=3 it is above the grand-canonical threshold only if Js/J ≳ 0.08 or Js/J ≤ −2. The
   canonical threshold at ν=1/6 needs Js/J near 1 or larger.
2. **[numerical] Above threshold: pairing, not an m-label liquid.** The labels pair into a two-residue state. On q=1
   there is a two-mode (c=2-candidate) window near J≈3–4 t, which may hide a small gap, and a pair-locked phase
   (labels gapped, c ≤ 1) for J ≳ 6 t. On q=3 the result is **undecided**: K=π softening hints at period-2 locking.
3. **[numerical/proved] Detunings.** Pure D_m/α terms do not remove the like-label preference. The unlike contacts
   (gaps 5, 7, and G8) must be detuned by a fraction s ≈ 1 − J/J_c(0) of their blocking-induced potentials.

## Files and runtimes (1 core each)

| script | output | runtime |
|---|---|---|
| `model.py` (model, sectors), `tests.py` | `tests.json` | 2 s |
| `twobody.py` | `twobody.json` | 3 min |
| `gc.py` (N=2–4 clusters) | `gc_q*.json` | ≈10 min per branch |
| `gcalpha.py` | `gcalpha_q*_L24.json` | 2–5 min |
| `jc.py` (canonical J_c; `q nu Lmax ratio sign [maxminority]`) | `jc_*.json` | L≤48 full: 4 min; ≤2 minorities to L=64: 5 min |
| `mixed.py` (all sectors at chosen J), `analyze_mixed.py` | `mixed_*.json` | L=48: ≈10 min |
| `targeted.py` (selected sectors, L=60–80) | `targeted_*.json` | 2–10 min per composition |
| `stiff.py` (twist stiffness) | `stiff_*.json` | L=64: 15 min |
| `ent.py` | `ent_*.json` | ≤5 min per J |
| `detune.py` | `detune_*.json` | 10 min total |

Logs are in `logs/`. Run with `OMP_NUM_THREADS=1`.
