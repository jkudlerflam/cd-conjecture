# Mixing all m residues: diagnosis, a weak-exchange mechanism, and its range

Claude Opus 5.5 (`allmix` worker) for Sal Pace, 2026-12-11. Part of [the midrange-labels study](../README.md).
Tags: **[proved]** = complete argument here; **[numerical]** = ED with the scripts below; **[heuristic]** = interpretation.
Sizes are small: N ≤ 9 particles, L ≤ 64. No central charge is assigned anywhere. Not adversarially reviewed.

## 1. Diagnosis

**Exchange graph [proved].** On P4, consecutive particles with residues a, b have gap g ≡ b − a (mod m). A
residue-conserving swap of a contact (a, a+k) → (a+k, a) must therefore change the gap from g ≡ k to g′ ≡ −k. The gap
is unchanged only if 2k ≡ 0, i.e. k = m/2.

* **q=3 (m=3).** Every unlike pair differs by ±1, and the derived 5↔7 moves (long and short) swap every unlike contact.
  **The exchange graph is already complete.** Missing exchanges do not explain the two-residue pairing at q=3.
* **q=1 (m=4).** The derived 5↔7 moves swap only labels differing by ±1. Pairs (a, a+2) (contact gap 6) have no
  exchange. This 0↔2 swap is the pair translation {x,x+6} ↔ {x−2,x+4}, the only kinematically possible form
  (ordercount §2). For residue words the transpositions present are those of the 4-cycle graph, not of K4.

**Contact energies.** The minimal contact for difference d is gmin(d) = 4+d at q=1 (4, 5, 6, 7). At q=3 it is 3, 7, 5
for d = 0, 1, 2. Default K_m gives these contacts different energies: V4 = −2, plus +16/3, +20/3, +2 from blocking at
q=1; −2t, +2t, +2t at q=3. Range-≤8 diagonal jets can equalise them [proved: within P4 any two particles at distance
≤ 7 are consecutive, so V5, V6, V7 are ordinary two-body terms of range ≤ 8]. With every unlike contact set to the like
value (the "s=1" point), H restricted to each residue word is t times the graph Laplacian. **At J=0 every residue word
then has an exact zero mode** (MANYBODY §3).

**Length coupling: an intrinsic, non-tunable label–charge coupling [proved formula / heuristic effect].** At q=1,
Σ_i gmin(d_i) = 4(N+W), where W = Σd_i/4 is the residue word's winding number. At q=3 it is 3N + Σd_i + 3·#(d=1).
A swap changes the middle contact d → m−d and each outer contact by ±1, so W changes by 0 or ±1. Each unit of W uses
m sites of free volume. Contact potentials cannot remove this: it would need a potential c·(g mod m) on gaps of every
length. As a result, label dynamics always moves free volume (charge). The coupling favours short words (like contacts,
then ascending d=1 at q=1), and dense fillings punish it hardest. At q=3, ν=1/5 (mean gap 5 < (5+7)/2), the ground
compositions are a majority residue plus minorities (126, 036 at L=45, all J) [numerical].

**What "democratic" would need, and whether it is consistent [proved].** SU(m)-like dynamics would need (i) a
transposition for every unlike pair, (ii) contact energies independent of d, and (iii) a swap with no length or charge
change. (i) and (ii) are possible with residue conservation. (iii) is impossible for k ≠ m/2, because g ≢ g′. The best
possible is the regime where (iii) acts only perturbatively, as below.

## 2. Effective-model ED

`amodel.py` splits H = H0 + J·XL + Js·XS + J2·X02 + Σ dV_g D_g. Here H0 is K_m+2tN from manybody/model.py, XL/XS are
the derived 5↔7 moves, and X02 is the q=1 0↔2 pair translation. Convention: H ∋ −J[forward] + h.c. `test_amodel.py`
checks it against manybody `Sector` to ≤1e-12 relative. X02 is new code on the same move routine; it was checked only
for hermiticity. `scan.py` gives the ground energy per composition, minimised over T^m momenta. "s=1" means
dV = (−16/3, −20/3, −2) on gaps (5, 6, 7) at q=1 and (−2t, −2t, −8) on (5, 7, 8) at q=3.

**Reference [numerical, `xxm.py`].** The pure su(3) "XX" word chain (unlike-only transpositions, ring) has
E0/N = −0.85 / −0.82 / −0.82 for balanced compositions at N = 6, 9, 12, against −0.67 / −0.64 / −0.64 for two-residue
ones. Exchange alone strongly prefers all-m mixing.

Ground compositions at s=1 (ΔE = gap to the next composition, in units of t) [numerical]:

| branch, filling | L (N) | J (=Js or =J2) | winner | runner-up | two-residue best |
|---|---|---|---|---|---|
| q=1, ν=1/8, J2=J | 64 (8), K=0 | 0.1 / 0.25 / 0.5 | **2222** | 1223 +0.026 / +0.063 / +0.117 | 0044 not in top 6 (> +0.1) |
| q=1, ν=1/8, J2=0 | 64 (8), K=0 | 0.1 / 0.25 / 0.5 | 2222 (marginal) | 1133 +0.001 / +0.007 / +0.023 | 0044 +0.008 / +0.017 / +0.028 |
| q=1, ν=1/8, J2=J | 32 (4) | 0.1–2 | **1111** | 0112 +0.06…0.76 | 0022 +0.11…1.2 |
| q=1, ν=1/8, J2=0 | 32 (4) | 1, 2 | 0022 | — | — |
| q=1, ν=1/6, J2=J | 48 (8) | 0.1 / 0.25 / 0.5 | 2222≈1214 (≤0.009) / 1214 / 1214 | 1124 | 0224 +0.014…0.05 |
| q=1, ν=1/6, J2=0 | 48 (8) | 0.1–2 | **0044** (two residues) | — | — |
| q=1, ν=1/6, J2=−J | 48 (8) | 0.1–0.5 | 2222 | 0224 +0.015…0.02 | — |
| q=3, ν=1/6 | 36 (6) | 0.1, 0.25, 0.5 | **123** | 222 +0.007…0.07 | 033 +0.03…0.07 |
| q=3, ν=1/6 | 36 (6) | 1–4 | 033 | — | — |
| q=3, ν=1/6 | 54 (9), K=0 | 0.1 / 0.25 / 0.5 | **135** | 234 +0.010 / +0.048 / 045 +0.055 | 045 +0.04…0.07 |
| q=3, ν=1/6 | 54 (9) | 1 | 045 (two residues) | 135 +0.06 | — |
| q=3, ν=1/5 | 30, 45 | 0.1–1 | 114/024; 126/036 | majority plus minorities | — |
| q=3, default contacts (s=0) | 36 | ≤1 | 006 (like) | — | J ≥ 2: 024 → 033 |

Without the G8 shift (range 9), q=3 L=36 with V5=V7=−2t gives the same ordering: 123 < 222 < 033. With V7 alone the
winner is 114 (`scan_q3_L36_d.json`).

Reading [numerical, small sizes]:

* The all-residue regime is **weak exchange at the Laplacian point**: J ≲ 0.25–0.5 t with s=1 contacts, at the lower
  density (ν=1/6 for q=3, ν=1/8 for q=1). There the ground state contains every residue.
* On q=1 the clearest case is J2 ≈ +J, with the 0↔2 exchange present: 2222 at L=64, 1111 at L=32.
* Above J ≈ 0.5–1 t the two-residue pairing of MANYBODY returns, even with a complete exchange graph (q=3) and equal
  contacts. So pairing is a strong-exchange effect, not only a missing-exchange effect.
* Compositions in the mixed regime are nearly degenerate: spreads of 0.001–0.05 t at N=8–9, and the winner is often
  slightly unbalanced (135, 1214).
* Whether this is a multi-component liquid (imbalance gap ∝ 1/L), a label ferromagnet-like multiplet, or something
  else **cannot be decided at N ≤ 9**. No twist stiffness or L-scaling at fixed composition was run (time).

**[heuristic] Why weak exchange works.** At s=1 and J=0 all words are degenerate zero modes. First-order degenerate
perturbation theory gives a word Hamiltonian −J·Σ(unlike transpositions), with amplitudes weighted by contact
probability and free-volume ratios. That is an su(m)-XX-like chain dressed by the length coupling. Its bare version
prefers balanced all-m words (reference above). At larger J the length coupling and pair resonance (unlike pairs bound
across gap 5/7) take over, and two-residue pairing wins.

## 3. Realisability at range ≤ 8

* **q=3: nothing new is needed beyond the existing study [proved kinematics].** The derived exchange (direct range-8
  jet, README item 2) plus V5, V7 diagonal jets (range 6, 8) give the whole s=1, small-J model. G8 is not needed.
* **q=1: the 0↔2 swap.** Its direct span is 9 [proved]. {x,x+6} → {y, y′} needs y ≡ x+2 and y′ ≡ x (mod 4) with
  y′−y ≡ 2 (mod 4) and y′−y ≥ 6. The minimal unions are [x, x+8] or [x−2, x+6]. Three-particle processes cannot do
  better: three particles in P4 already span ≥ 9. So **no direct range-8 ε⁶ jet makes it**. The ordercount gadget
  `q1_Rprime_swap02_R7` (two ε⁵ range-7 jets through the gap-3 pair {0,3}, amplitude −ab/c3 = −3/8 for unit jets)
  gives it at ε⁶, and was reported clean at L=16 (ORDERCOUNT §3) [numerical, theirs]. The sign of J2 is set by
  sign(ab), so J2 = +J is reachable. V5, V6, V7 are range ≤ 8.
* **Not done:** independent microscopic check (advhier/rmicro at L ≥ 15) of the q=1 swap gadget, alone or combined
  with the `q1_heavy_R8` exchange composite and the diagonal jets. Cross terms between the two composites are
  unverified. This is the first thing to check next.

## 4. Obstructions

* **Exact SU(m) label symmetry is impossible with conserved residues** for any m ≥ 3 [proved, §1]. Every swap with
  k ≠ m/2 changes the contact length, so labels and charge are always coupled.
* **No range-8 *direct* realisation of the q=1 0↔2 exchange** [proved, §3]. A range-7 composite exists. So all-m
  mixing is not excluded within range 8 for m=3, 4.

## Files and runtimes (1 core)

| file | content | runtime |
|---|---|---|
| `amodel.py`, `test_amodel.py` | split model, check vs manybody | 5 s |
| `scan.py` | per-composition ground energies | L≤36: <1 min; L=45, 48: 2–5 min; L=54 (K=0, 7 comps): 6 min; L=64 (K=0): ≈2 min build + ≈3 min per point |
| `xxm.py` → `xxm.json` | su(3) XX reference | 3 min |
| `scan_q*_L*_{a,b,c,d}.json`, `pts_*.json`, `logs/` | data and parameter points | |
