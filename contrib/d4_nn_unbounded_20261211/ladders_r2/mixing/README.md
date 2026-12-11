# Round 2, mixing workstream: can NN inter-leg terms make residue labels miscible?

Status: FINAL (2026-12-11). Claude Opus 5.5 for Sal Pace. Nothing here has had human review. The adversary had
posted no objection to this folder when it was finished.

Tags: [proved] = argument given here; [numerical] = finite computation with the script named; [heuristic] = not
controlled. Energies are in units of the leg-hop amplitude t of the leading model (t = 1 for m = 4, t = 128/3 for
m = 3), and every coupling below multiplies r⁶ in the literal bond.

## Summary

* **m = 3: requirement (2′) is met in a window, at the few-body level [numerical].** The bond is two period-3 qubit
  parents plus order-r⁶ rung hop τ = t, rung contact W = 10t, diagonal contacts Vp = Vm ≈ −2.2t, and plaquette pair
  exchange X = −2t. Mixed-residue sectors are then lowest, with no bound clusters, at N = 3 (L = 48, 72) and
  N = 4 (L = 36, 48). Label exchange is at the hop order (via τ, as in round 1). The window is roughly
  Vp = Vm ∈ [−2.1, −2.31]t at X = −2t, about 10% of the coupling, so the tuning is moderate.
* **m ≥ 4: these inter-leg terms cannot do it [proved structure + numerical].** NN inter-leg contacts reach only
  residue differences 0 (rung) and ±1 (diagonals). Pairs with |Δ| ≥ 2 feel only τ. For m = 4, the Δ = 2 pair energy
  is above the like-pair energy for every τ ∈ [0.1, 10] and W ∈ {0, ∞}, and no mixed sector containing Δ = 2 pairs
  is ever lowest. At best the ground state is a two-residue (a, a+1) mixture. **So this class gives no growing label
  set**, and m = 3 is an isolated member, not a family.
* Zig-zag (one-site-invariant range-3 qubit) emulation is **incompatible** with every mechanism here [proved].

## 1. The complete class of leading inter-leg terms [proved]

Take the leading manifold of two period-m rank-one qubit legs: blockade, no same-leg pair at separations in the
forbidden set (1,2,3 for m = 4; 1,2,4 for m = 3). On it, every residue-content-preserving NN two-rung operator
reduces to one-body terms plus five couplings:

τ (σ⁺_Aσ⁻_B + h.c.) on a rung; W n_A n_B on a rung; Vp n_A(x)n_B(x+1); Vm n_B(x)n_A(x+1); and X, the plaquette pair
exchange |B_x A_{x+1}⟩⟨A_x B_{x+1}| + h.c.

Reason: any two-rung configuration with three or more particles contains a same-leg NN pair, which is blocked.
Conditioned rung hops therefore vanish. The two-particle moves that preserve content are exactly the ones listed.
Diagonal hops change residue, so they are excluded. Because the r⁶ terms sit at the leg dynamics order, the leading
model is H_A + H_B + (those five) − μN. This is `effmodel_contacts.py`.

**Literal checks** (`literal_check.py`; legs diagonalized exactly, all levels, all contents):

| m | L | max \|E/r⁶ − E_eff\| at r = 0.12, 0.06, 0.03 | data file |
|---|---|---|---|
| 4 | 8 | 0.54, 0.144, 0.037 (bandwidth 24) | `data/literal_check_m4_L8.txt` |
| 3 | 6 (at the mixing point) | 31.5, 8.3, 2.1 (bandwidth 1041) | `data/literal_check_m3_L6.txt` |

Both columns are O(r²) relative [numerical]. A full literal 12-qubit ED built from the candidate `bond()` (m = 3,
r = 0.15, 0.1) approaches the effective lowest levels: the deviation is 12 and then 9 r⁶-units, consistent with
an O(r⁷) leg–rung cross correction. This validates the bond file.

**Key structural fact [proved].** Two particles can touch across the legs only at offsets 0 and ±1. Offset 0
requires equal residues, and offset ±1 requires Δ = ±1. So W acts only on like pairs and Vp, Vm, X act only on
Δ = ±1 pairs.

## 2. Two-body scattering lengths (`scatlen.py`, `two_body_scan.py`)

Ring energies at total momentum 0 give a via cot(kL/2) = −ka, with E + 2τ = 4t(1 − cos mk).

* Like pairs are soft because of the leg's threshold (ferromagnetic SWAP) resonance: for m = 3, τ = t, W = 10t,
  a_like = −6.09 sites (converged over L = 72, 144, 216).
* For m = 3 unlike pairs, Vp = Vm = V tunes a_unlike. At X = 0: a_unlike = a_like at V ≈ −4.2t, and the
  unlike two-body bound state appears at V ≈ −4.31t [numerical].
* At two-body level X shifts the effective V: X = −2t, V = −2.2t reproduces V = −4.2t to every digit. X does
  change the many-body physics, though (§3).
* m = 4, Δ = 2 (`two_body_m4.py`, `data/two_body_m4_L128.txt`): at L = 128, E·L² for (1,0,1,0) is 302 to 360, above
  the like value (43 to 278) at every τ ∈ {0.1, 0.3, 1, 3, 10} and W ∈ {0, 1000}. V and X leave Δ = 2 unchanged
  (`two_body_scan.py`).

## 3. Few-body sector energies (`sectors.py`, `scan_m3_N4.py`, `scan_m4_N4.py`)

**m = 3, τ = t, W = 10t, X = −2t.** Sector ground energies in units of t, threshold 0; negative means a bound
cluster.

| V | L, N | ordering |
|---|---|---|
| −1.8 | 48, 4 | 004 0.377 < 013 0.467 < 022 0.498 < 112 0.527 (like lowest) |
| −2.1 | 48, 4 | **022 0.312 < 112 0.328** < 013 0.342 < 004 0.377 |
| −2.2 | 36, 4 / 48, 4 | **022 0.312 / 0.220 < 112 0.345 / 0.234** < 013 < 004 0.579 / 0.377 |
| −2.2 | 72, 3 | **111 0.0688 < 012 0.0713** < 003 0.0893 |
| −2.3 | 48, 4 | **022 0.114 < 112 0.125** < 013 0.232 < 004 0.377 |

All energies are positive, and E·L falls slowly with L. A mean-field reading of the N = 4 data gives
g_like ≈ 3.2 > g_unlike ≈ 1 to 1.6 > 0, which is the miscible window for a two-component Bose gas [heuristic].

At X = 0 the same two-body tuning instead binds (2,2) clusters: (0,2,2) = −1.22 at L = 48, V = −4.2t, and
binding starts near V ≈ −3.4t, before a_unlike reaches a_like. **So X is essential.** Without X, the unlike
attraction that (2′) needs produces dimer–dimer clusters first, because the like same-leg attraction −2t at
separation m binds two Δ = 1 dimers [numerical].

**m = 4** (L = 32, N = 4, 45 parameter points). Whenever a mixed sector is lowest and unbound, it is 0022, two
adjacent residues. 0202 (Δ = 2) and 1111 are never lowest unbound. Wherever 1111 is low, all sectors are bound
[numerical].

## 4. Other ideas tested or excluded

* **Zero-energy mixed words from frustration-free legs [proved].** With τ = 0 and W, V ≥ 0, the ladder kernel is
  ker H_A ⊗ ker H_B. That contains mixed states (Dicke_a on A ⊗ Dicke_b on B, a ≠ b), but at most one label per
  leg, so two labels in all. τ ≠ 0 is not sign-definite and lowers like states.
* **Same-residue repulsion λD_m (phenomenological, not a literal NN term).** Even λ = 20 with W = 20 leaves like,
  Δ = 1 and Δ = 2 pairs at about the hard-core energy (0.091, 0.086, 0.095 at L = 64). It does not separate Δ = 2.
  A literal source would be the q-detuning α (d|α|²D_m), which carries a number-changing term. I did not pursue it.
* **Interleg molecules with the label in the internal offset [proved].** NN contacts bind only at offsets
  {−1, 0, 1}, so the internal label set is at most 3. Moving a molecule takes two leg hops, at order r¹² against
  r⁶ binding.
* **Different leg periods m_A ≠ m_B [proved].** A rung hop preserves x, so only x mod gcd(m_A, m_B) is conserved.
  Coprime periods destroy the labels.
* **Label words where neighbours differ by ±1 (the m ≥ 4 best case) [heuristic].** These are walks on Z_m with
  two choices per particle, so the label sector has c ≤ 1. That does not grow with m.

## 5. Zig-zag compatibility [proved]

In the one-site-invariant range-3 qubit chain (A_x = 2x, B_x = 2x+1) the rung (2x, 2x+1) and the diagonal
(2x+1, 2x+2) carry the same term. A rung hop τ therefore comes with an equal hop B_x → A_{x+1}, which changes the
residue x mod m. Any nonzero inter-leg hop then breaks residue conservation at the hop order, and with no
inter-leg hop there is no exchange. The m = 3 point also uses W ≠ Vm (10t vs −2.2t). **None of these mechanisms
is zig-zag compatible.** A period-2 qubit chain (rung ≠ diagonal) can host them.

## 6. Caveats

* The m = 3 window is a few-body result (N ≤ 4, L ≤ 72). Whether a finite-density mixed liquid has gapless label
  modes was not tested. The label sector has U(1)² from content conservation and Z₃ from translation.
* Hierarchy: blockade 1, dynamics about 42r⁶. The literal error at r = 0.03 (about 0.05t) is comparable to the
  sector splittings (0.03 to 0.1t), so the effect needs r ≲ 0.01.
* m = 3 is a single member. Even ideal mixing gives at most three label species (c ≤ 3), not a family.

## Files

* `effmodel_contacts.py`: `legdata(L, q)`, `build(L, q, content, pars)`, `lowest`, `cyclic_reps`. Leg models
  for m = 3 and 4 only; leading models for m ≥ 5 are not tabulated in the repository.
* `literal_check.py`, `scatlen.py`, `sectors.py`, `two_body_scan.py`, `scan_m3.py`, `scan_m3_N4.py`,
  `scan_m4_N4.py`; outputs in `data/`.
* Candidate bond: [../../candidates/r2_mixing_contacts.py](../../candidates/r2_mixing_contacts.py). Its defaults
  are the m = 3 mixing point; `bond(4, ...)` gives the m = 4 test bed.

Example: `OMP_NUM_THREADS=1 python3 sectors.py 3 48 4 '{"tau":1,"W":10,"Vp":-2.2,"Vm":-2.2,"X":-2}'` (pars in
units of t).
