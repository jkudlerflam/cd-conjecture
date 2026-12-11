# Adversarial review: ladder_scoring/ladder_fd (m = 3 total c, finite density)

Status: FINAL for this pass. Adversary agent, Claude Opus 5.5, for Sal Pace, 2026-12-11. Nothing here has had human review.
Target: [../ladder_fd/NOTES.md](../ladder_fd/NOTES.md) claims L1–L3. Context: ladders_r2 README and adversary M1.

**Independence.** All analysis code here is my own (`legs.py`, `ladk.py`, `zm.py`, `zm2.py`, `twobody.py`,
`analyse.py`). Nothing from ladder_fd or `lad.py` is imported. The only teammate import is the model definition
`ladders_r2/mixing/effmodel_contacts.build`, used read-only in `check_build.py` as the reference.

**Model.** m = 3 leading two-leg residue ladder, t = 128/3 (r⁶ units), τ = t, W = 10t, X = −2t, Vp = Vm = V = −2.2t
(literal mixing point). `ladk.py`: own leg enumeration (blockade 1, 2, 4), restricted to residue contents (0, n₁, n₂);
T³ momentum k = 0 sector (representatives, orbit norms); numba CSR + scipy eigsh. Species twist: each hop j → j+3 of
a residue-r particle carries exp(3iφ_r/L). After the gauge B → −B every off-diagonal element is ≤ 0 (leg hop −t,
rung hop −τ, X = −2t), so the untwisted H is stoquastic and each content ground state is nodeless, hence at k = 0.

## Cross-checks [numerical]

* `check_build.py` → `data/check_build.txt`: own k = 0 ground energies equal the full real-space ground energies of
  `effmodel_contacts.build` to 1e-9 for (L, content) = (18, 011), (18, 022), (24, 022), (24, 013), (21, 023).
* Against ladder_fd: L = 24, 022, k = 0 dimension 742 and levels −3.438933, −2.264198, −2.200510, −2.123748 (identical
  to `spec_m3.jsonl`); L = 36, 033: E₀ = −5.0641856, Δ_s = 0.768544, C_s = 0.0099678 (identical to `lutt_m3.jsonl`);
  L = 27, 033: E₀ = −4.520795 (NOTES: −4.521). Dimension L = 54, 033: 1 233 486 (NOTES: "1.2M").
* Twist step: at L = 36, φ = 0.1 gives C_s = 0.010005 against 0.009968 at φ = 0.25 (0.4 %), so φ = 0.25 is in the
  quadratic regime.

## L2 (key claim): label mode gapped, so c_total → 1

PLACEHOLDER_L2

## L1: content landscape and density window

PLACEHOLDER_L1

## L3: m = 4 label velocity

PLACEHOLDER_L3

## Verdicts and required wording

PLACEHOLDER_V

## Files

`legs.py` (leg enumeration, dimension counts), `ladk.py` (k = 0 ED with species twist), `check_build.py`,
`zm.py` (small sizes: E₀, label move, twists, charge N ± 2), `zm2.py` (large sizes, one build per sector, warm-started
twisted Lanczos), `twobody.py`, `analyse.py`. Data: `data/zm.jsonl` (all zero-mode records), `data/analyse.txt`,
`data/twobody.txt`, `data/check_build.txt`, logs `data/zm_L48_N8.log`, `data/zm_L54_N6.log`.
