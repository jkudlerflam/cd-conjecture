# Many coexisting quasiparticle species at d = 4 (constructions_species)

Status: FINAL for this round (Claude Opus 5.5, agent team, for Sal Pace, 2026-12-11). Nothing here has had human
review. The adversarial review ([adversary/ATTACK.md](../adversary/ATTACK.md)) has been applied; edits are marked
(corrected after adversary, see adversary/ATTACK.md). Tags: [proved] = complete elementary argument given here; [numerical] = finite-ring computation with the
script named; [heuristic] = physical reasoning; [recalled] = from memory, not re-read.

Microscopic d = 4 throughout: a site is |0>,|1>,|2>,|3> with U(1) charge q = (0,1,2,3) (on-site occupation 0..3,
"vacuum, particle, doublon, triplon"). No markers or vacancies beyond these four states.

## Question

Dilute gas over the product vacuum |00…0>. Besides single particles, n-particle bound states (clusters, "strings")
have their own bands E_n(K). At chemical potential μ species n has a Fermi sea iff E_n,min < nμ. If a tunable
parameter brought a growing number of species into the ground state at once, each with Fermi points at nonresonant
momenta, c would grow like the number of species. We tested whether this can happen.

## Verdict

**No growing-c mechanism was found, and the attempt exposes a structural reason.** Every way we found to put many
species within a small window of energy per particle produced one of three things:
1. a collapse or ferromagnet-like line, where all clusters become degenerate at K = 0 and bigger clusters always
   win;
2. weakly bound molecules of the few robust species, whose binding is at most n·W and so is no larger than the
   Fermi energies at which they would coexist;
3. heavy clusters, whose bandwidth decays exponentially in n.

The largest number of **robust** species (gap to their own continuum larger than the window) found among the
hill-climbed optima of a 16-parameter d = 4 family is 2. With on-site doublons and triplons it is 3 by design, which is d − 1.

## Claims

| # | Claim | Tag |
|---|---|---|
| S1 | **Superadditivity / dilute-limit selection.** On the infinite chain (finite-ring tables B1, B3 test it only up to O(1/L) (corrected after adversary, see adversary/ATTACK.md)) E_{n+m} ≤ E_n + E_m, so e_n = E_n/n has inf e_n = lim e_n (Fekete). In the dilute limit μ ↓ inf e_n, only minimisers of e_n are populated. If the inf is approached only as n → ∞, the onset is a bulk (first-order) transition with no dilute species. | proved (elementary) |
| S2 | **Stoquastic bonds cannot have distinct degenerate species.** If all off-diagonal bond elements are ≤ 0 in the occupation basis (e.g. any Bose–Hubbard-type bond with −t hops and arbitrary U, V), Perron–Frobenius puts the band minimum of every charge-n sector at K = 0. So if e_n = e_m = e_{n−m}, the n-cluster sits at the bottom of the (m)+(n−m) continuum, K = 0 + 0. It is a zero-energy resonance, not a separate species. | proved (PF + translation averaging); the "resonance = not a species" reading is heuristic |
| S3 | **Window lemma.** Suppose species a, b, n = n_a + n_b all have e within W of the minimum e*. If K_n = K_a + K_b (resonant), then the binding E_a + E_b − E_n lies in [−nW, nW]. Resonant species inside a window are therefore molecules bound by at most nW, which is the scale of the Fermi energies at which they coexist. Only species whose minima are **nonresonant** (K_n ≠ any sum of the minima of a decomposition into window species) keep an O(1) gap to their own continuum as W → 0. | proved (one line: E_a+E_b−E_n = n_a(e_a−e*)+n_b(e_b−e*)−n(e_n−e*)) |
| S4 | **Dipole counting.** Translating an n-cluster by one site changes D = Σ_j j q_j by n. One U(1) NN bond term moves at most charge 3 across one bond, so it changes D by ≤ 3. Hence the cluster hop is of order ≥ ⌈n/3⌉ in the transfer amplitudes. With a gap Δ to the rearranged configurations, the bandwidth is W_n ≲ t(t/Δ)^{⌈n/3⌉−1}. | counting proved; bandwidth estimate heuristic, checked numerically (B2) |
| S5 | Real (time-reversal-invariant) reflection-symmetric bonds put single-valley minima at K ∈ {0, π}. With Z_2-valued minima, the species set {1,2,3} cannot be pairwise nonresonant, and once {1,3} are species no n ≥ 4 is nonresonant. Larger sum-free charge sets (e.g. {k,…,2k−1}) are not excluded combinatorially, but they need heavy clusters (S4). | proved (finite case check) |
| B1 | Truncated Bose–Hubbard (t = 1, U n(n−1)/2, V n n): the dilute-limit species (argmin e_n, n ≤ 7) is only ever 1, 3 (on-site triplon), 6 (triplon pair) or "7*" (collapse). Several n within W = 0.05 of the minimum occur only next to the collapse line, where e_n decreases monotonically in n (table below). | numerical, L = 16 (and L = 20 spot check) |
| B2 | Strong binding (U = −12, V = −6): cluster bandwidths W_1..W_6 = 4, 1.2, 0.16, 0.28, 5e−3, 6e−5 (n = 7 unbound). | numerical, L = 14 |
| B3 | Search over a 16-parameter U(1) family (6 independent single transfers, sign-free, so non-stoquastic sign patterns are allowed; U2, U3; 6 NN V_ab; 2 pair transfers), about 7 × 10^3 bonds. We maximised the number of bound, mobile clusters n ≤ 6 within W = 0.1 of min e_n, with a collapse guard (n = 5, 6 above the window). Best: 4 "species" {1 at K=0, 3 at K=π, 4 at π, 6 at 0}. Only 1 and 3 are robust; the n = 3 gap to its continuum is 0.55. The n = 4 = 3+1 and n = 6 = 3+3 clusters are resonant molecules whose nominal binding 0.04 is below W, as S3 predicts; whether they are bound or unbound is **not resolved at L ≤ 14** (two-body scattering states are shifted by O(1/L), several 10^−2, and the bound test uses δ = 0.02) (corrected after adversary, see adversary/ATTACK.md). Either way they are not robust species. Extending to n ≤ 10 shows further triplon clustering (e_9 < e_6 < e_3; collapse tendency, n ≥ 9 on L = 12 is not dilute). Among the 24 hill-climbed optima none has more than 2 robust species (gap > W) in the window (only the optima are stored). | numerical, L = 12, 14 |
| L1 | Integrable analogues: in the gapless XXZ chain the T = 0 state in any field holds only real roots; strings have no Fermi sea. Attractive Lieb–Liniger bosons collapse into one McGuire cluster (E ∝ −N³). Attractive two- and three-component Fermi gases (Gaudin–Yang, Sutherland/Takahashi, Guan–Batchelor et al.) have coexisting seas of bound states of sizes 1..N, but at most one sea per nesting level, so the number of seas is at most the number of nesting levels (N for N-component fermions; at most 3 for a nested gl(4)-type chain on a 4-state site). The spin-S Takhtajan–Babujian chain has one sea of 2S-strings. Integrability (reflectionless scattering, separately conserved string numbers) is what lets several string seas coexist. Whether the count is capped by the rank (≤ 3 at d = 4) is [recalled], unverified: rank-1 higher-spin chains in a field are the test case, and if they host several seas the cap is d − 1, not the rank (corrected after adversary, see adversary/ATTACK.md). | recalled (unverified) |
| H1 | Even a successful nonresonant multi-species gas is dilute and 1D. Generic interspecies scattering is reflecting at low momentum, so the gas is impenetrable. The low-energy theory is one charge mode plus a label chain whose exchange and label-diagonal energies are both O(ρ³). c = N then needs the label chain to stay miscible and gapless: requirement (2′) of [constructions_quantum](../../d4_nn_unbounded_20261211/constructions_quantum/README.md). It also needs any attractive interspecies channel not to bind a new, lower molecule, which by S1 restarts the cascade. Stable coexistence therefore needs all pairs of window species to repel. | heuristic |

## Why many degenerate species usually means a ferromagnet or a collapse (S1–S3 combined)

For bigger and bigger clusters of a single binding mechanism, E_n ≈ n e_∞ + 2σ (σ = surface energy).
- σ > 0: e_n decreases toward e_∞, the largest cluster wins, and the onset is first order (collapse).
- σ < 0: clusters are unbound.
- σ = 0: all e_n are degenerate. That is the coexistence point with zero wall tension, i.e. the
  Heisenberg-ferromagnet-like point. There the n-strings are degenerate with n free constituents at K = 0, the
  dispersions are quadratic (z = 2), the compressibility is infinite, and the "species" are just the descendants of
  one multiplet.

The numerics (B1, the U = 2 cut in `line_bh.py`) show exactly this: e_n − e_1 = 0, −0.010, −0.018, …, −0.042 for
n = 1..7 at V = −0.8, monotone in n. The window holds all n only because the whole tower is collapsing at once.

The degeneracy can be evaded only by making the cluster minima nonresonant (S3), which needs non-stoquastic signs
(S2) and, at real couplings, sum-free charge sets (S5). Robust, mutually repulsive and nonresonant species of
growing size are then heavy (S4), so their Fermi windows shrink exponentially. Putting N of them inside a common
window takes N − 1 tunings with exponential precision. That is not a family at fixed couplings, and in any case
the d = 4 U(1) bond has only about 39 parameters.

## Best candidate (honestly: not beyond d − 1)

Three robust species is the natural ceiling of this mechanism at d = 4 [heuristic] (corrected after adversary, see adversary/ATTACK.md): single particle, on-site doublon and on-site
triplon. Their direct hops are single, pair and triple transfers, each a one-term NN move, and their on-site
energies U2 and U3 are tuned into a common window. That gives up to 3 Fermi pairs from one U(1), c = 3 = d − 1 at
best [heuristic; no search beyond n ≤ 6–10, L ≤ 16] (corrected after adversary, see adversary/ATTACK.md), and S5 requires complex hop phases to make all three nonresonant. We did not run many-body ED or DMRG on any
candidate, because none exceeded 3 robust species in the few-body data. The best sampled bond with 4 nominal
species (`search_s1.json`, entry with J = 3) has
p = [t10, t20=t11, t30=t12, t21, t31=t22, t32; U2, U3; V11, V12, V13, V22, V23, V33; P20, P21=P30] =
[0.733, −0.223, −0.783, −0.201, −1.0, −0.007; −2.004, −0.075; −0.185, −0.917, −0.994, 1.392, 0.425, 0.064; −0.075, 0.392].
That is 16 independent real couplings, and its four species reduce to 2 robust ones plus molecules (B3).

**Most serious objection** to any candidate of this type: S3 + S1. Every extra species that enters a small window
either is a resonant molecule of the existing ones, with binding of order the window and no protected identity at
finite density, or signals a cluster cascade toward collapse. The nonresonant alternative costs exponentially narrow
bands (S4).

## Files and runtimes (4-core container, OMP_NUM_THREADS=1)

* `fb.py`: few-body ED for U(1) d = 4 rings (multiset enumeration, translation reduction, sparse H(K)); `python3
  fb.py` runs a self-test against brute-force full-space ED (L = 6, N = 1..4, max deviation 6e−15; < 1 s).
* `scan_bh.py 16 7` → `scan_bh_L16.npz` (Bose–Hubbard grid, 25 × 17 points, 65 s); `an_bh.py scan_bh_L16.npz 0.05`
  prints the B1 table.
* `line_bh.py [L]`: U = 2 cut across the collapse line (~30 s).
* `bandwidth.py`: B2 (~2 min).
* `species.py`: 16-parameter family `inchworm(p)` and the species analysis (dispersions, continuum thresholds,
  bound test with δ = 0.02).
* `search.py SEED MINUTES W` → `search_s{1,2,3}.json` (3 × 30 min, W = 0.1); `inspect_cand.py`, `bign.py`
  (n ≤ 10 check, ~5 min).

## B1 table (L = 16; entry = argmin_n e_n / number of n ≤ 7 within 0.05; "7*" = minimum at the largest n, collapse)

Rows U from −8 to 4, columns V from −3 to 1 (regenerate with `an_bh.py`). Summary: in the region V ≥ 0, U < −2 the
species is the triplon (3). For strongly negative U at V < 0 it is the triplon pair (6). For U ≳ 0 at weak V it is
the single particle (1). Elsewhere it is collapse. Counts of 5–7 within the window occur only on the boundary
between "1" and "7*".
