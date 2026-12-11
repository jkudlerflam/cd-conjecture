# What each letter of the d=8 and d=7 wall bonds does

Claude Opus 5.5 (constructions_walls workstream), 2026-12-11. Extracted from
[d8 DERIVATION](../../d8_wall_band_20261204/DERIVATION.md), [d8 all-size proof](../../d8_arbitrary_chirality_20261207/analytic.md),
[d8 uniform walls](../../d8_uniform_walls_20261207/README.md), [d7 trimer](../../d7_wall_compression_20261207/TRIMER.md),
[d7 audit](../../d7_obstruction_audit_20261203/README.md). Status: [read] unless tagged.

## The d=8 bond (2 wall + 6 bulk)

| Letter | Charge | Role |
|---|---|---|
| `0`, `1` | 0, 2 | **Data.** Frozen classical bit; the effective fermion is the `1`. No data–data off-diagonal term except the weak imaginary exchange iτχ(\|10⟩⟨01\|−h.c.) at order τ=λ²g² (pair-sum separation only). Field −eτ on `1`. |
| `A`, `B` | −1, +1 | **Reading carriers** ("ordinary rail" D_0..D_{m−1}). Walk through data `s b ↔ b s` with amplitude −wσ_s(b), σ_A(b)=(−1)^b, σ_B=1 (this sign difference produces the Jordan–Wigner string). Reading = conversion `A1 ↔ B0` (amplitude g): A picks up a fermion, B deposits one. On-site energy a=4. |
| `X_A`, `X_B` | −1, +1 | **Express (traversal) rail** X_0..X_{m−1}: walk `X_s b ↔ b X_s` with amplitude −σ_s(b), energy a+D, **never converts**. Switch `P s ↔ P X_s` connects D_0–X_0 only next to a wall on the left. |
| `P` | 0 | **Wall** (ground). Never moves, never exchanges with data, so wall positions are exact integrals. Energy 2λ. |
| `Q` | 1 | **Excited wall**, energy U+2λ. Flip P→Q emits/absorbs one carrier on each side: left `0→X_A` or `X_B→0`, right `0→A` or `B→0`. Eliminating Q gives the **pair source** −λC†C, which on a junction with zero endpoints is −2\|00⟩−\|X_A,B⟩+\|X_B,A⟩. |

Mechanism (order λ²g² = t¹²): the pair source creates X_A in the left cell (at its right end) and B in the right
cell (at its left end), or X_B and A. The left carrier must run the whole express rail to the left end of its own cell
before it can switch and read, so **both carriers read their cells from the left end**. The two time orderings of the
two conversions give T_ij = −∫ f_{i+1}(t) f_j(t) dt with the *same* return-convolution profile f_r on both sides: an
aligned, positive (Gram-like) transfer. In the hierarchical limit (small w, large D) T ≈ E K E with K a factorial moment
matrix, so T+Tᵀ has n positive directions and the endpoint inertia argument forces ≥2N₊−n crossings. Intra-cell
two-flip processes cancel to a scalar (anticommutator), so there is no intra-cell dispersion; orbitals are degenerate
before the intercell transfer acts (requirement 1 of NN.md met *exactly*). Walls never move; spacing is selected at
order λ² by the pair-emission energy F(m,l) plus a wall chemical potential.

## The d=7 trimer (1 marker letter + 6 bulk)

Same six bulk letters `0,1,A,B,X_A,X_B`; the two wall letters are replaced by one marker letter `W` whose runs `WWW`
are walls. W never exchanges with data (carriers pass W through the bridge `sW↔Ws`, amplitude h). The source is the
second-order process `WW → X_A B` followed by the bridge, so only runs of ≥3 markers emit; a run of two does not.
Switch `W s ↔ W X_s`. Same aligned Gram, exactly n simple Fermi pairs for every n. Cost: 15 reversible supports, 18
penalty projectors, schedule g=t, h=t⁻³, U=t⁻¹², λ=t⁵, τ=t²⁸/4. Marker positions are conserved only up to virtual
processes; thermodynamic Bragg order open.

## Minimal ingredient list (what the leading-band proofs actually use)

1. **D (data):** two frozen letters per orbital with a conserved U(1) whose unit is the fermion; no intracell dispersion
   at the order of the transfer.
2. **R (reading):** a mobile carrier with two charge states differing by one fermion, converting with the datum it is
   adjacent to (`A1↔B0`), with species-dependent passing signs so that one round trip produces the JW string.
3. **S (pair source):** one local object that emits a neutral pair, one carrier into each adjacent cell, at the same
   order, so that the two carriers overlap in time (this is what makes T a *time-integral Gram* instead of rank one;
   a sequential emit–absorb–emit through a single intermediate factorizes and gives rank one).
4. **X (traversal / alignment):** on one side, a way for the carrier to cross its whole cell **without reading** and
   then read from the far end, in both charge states (out empty, back full or vice versa). This is the only thing the
   express letters do. Without it the readout is mirror-reflected; see [SIGNATURE.md](SIGNATURE.md): the forced count
   collapses from n to ≤1 [proved for mirror-symmetric cells].
5. **W (wall):** an object that never passes data (exact or energetically protected wall positions), terminates
   carriers, defines the left end for the switch, and carries the source.
6. **Selector:** an order-λ² energy depending on cell length (from S itself) plus a wall chemical potential.
7. **Controls for nonresonance:** weak field on `1` and weak imaginary data exchange: no extra letters.
