# resonant_r5/passing: real (resonant) passing of extended label objects at d = 4 NN

Status: FINAL (Claude Opus 5.5 for Sal Pace, 2026-12-11). Adversary items PA1–PA4 (../adversary/ATTACK.md) are applied.
Nothing here has had human review.
Tags: [proved] = argument given here; [numerical] = finite computation, script named; [heuristic] = not controlled;
[recalled] = from the literature, from memory.

## Verdict

**No d = 4 NN construction with resonant passing and a protected growing label set was found.** The question is
settled negatively in two classes, both at **first order around an exactly degenerate classical face**:
(i) letter-conserving moves on an unconstrained manifold (T1, proved), and (ii) two-lane diagonal-energy models with
label-blind hops, energies in {−1, 0, 1, ∞} (T4, exhaustive numerics). The non-perturbative regime, where
overlap costs O(t) rather than 0 or ∞ (the Hubbard-type regime in which point objects at d = 4 pass with a
fermionic sign), is **not covered** (adversary PA1/PA4). Real passing avoids the window lemma (there is no
swap term), but at d = 4 it appears [heuristic] to run into a membership problem: when letters move one at a time, a local move cannot tell
which object a letter belongs to. Protection and passing then exclude each other.

| # | Statement | Status | Where |
|---|---|---|---|
| T1 | **Letter-conserving caterpillar = trace monoid.** If the low-energy manifold contains all words and the moves are adjacent transpositions xy ↔ yx on an independence relation I (any amplitudes, signs or phases, fermionic π flux included), the Krylov invariant is (#0, trace of the non-background projection). A label set that passes pairwise and is protected at finite density has at most α(I) ≤ \|Σ′\| = 3 members, all single-letter-type species. Words never qualify: either they cannot pass (frozen order, as in t-J_z), or their letters migrate between objects. | proved (projection lemma + Lyndon–Schützenberger); checked exhaustively for all 8 relations on 3 letters, labels up to length 5 | §1, `t1_traces.py` |
| T2 | **Exact protection of an unbounded label set is possible at d = 4 NN, but only with frozen order.** Caps + messengers bond (`candidates/r5_pass_capmsg.py`): label k = number of body letters between paired caps, conserved by the literal bond at every order and for any amplitudes. Objects move: a messenger emitted at one cap and absorbed at the other translates the object. The order of labels is frozen, because caps never cross, and the bond uses all four letters. Effective hopping t_eff(k) = t²t_x^k/μ^{k+1} matches the literal sector ED, with relative error ∝ μ⁻². | exactness proved + Krylov-checked; t_eff numerical | §2, `capmsg_checks.py` |
| T3 | **The two-lane road loses labels to content transfer.** In the literal ladder `candidates/r5_pass_lanes.py`, leg and diagonal attraction are equal, so every lane word of an object is degenerate and lane changes are real first-order moves. A run end hopping into a one-rung gap towards another run is also resonant, so contents (2,3) → (1,4), (3,2), (4,1) at first order, while translating an isolated run needs order k. First-order model vs literal ED: error ∝ t². | numerical (move graph exact; ED L = 7) | §3, `lanes_checks.py` |
| T4 | **Exhaustive two-lane class.** Diagonal NN energies (7 symmetry orbits, values {−1, 0, 1, ∞}) × label-blind particle hops (rung / leg / diagonal on/off): 13 824 first-order models. None has blocks of lengths 1, 2, 3 that both exchange order and keep their contents; none protects all three pairs at all. Labels {2, 3, 4}: protection occurs only for immobile blocks (9296 models); none is mobile and protected, and none exchanges and protects. | numerical, exhaustive in the class | §4, `lanes_search.py`, `lanes_search2.py` |
| T5 | **Effective label model, if passing were achieved.** Label-blind resonant passing with a fermionic exchange sign gives a U(n)-symmetric (SU(n) Hubbard / t-J-type) model, so c = n at incommensurate filling, possibly up to 2n with two open lanes [speculation]. "Free passing ⇒ n decoupled Luttinger liquids" holds only if each species is separately conserved and inter-species interactions are absent. Label-blindness makes them SU(n)-symmetric rather than absent, which is still c = n. | heuristic + recalled | §5 |

(a) **Rigid motion:** a second lane does not help. Each rung is one d = 4 site, so a single term that translates a
length-s word rigidly needs window s + 1 (O2a(i) unchanged) [proved]. At NN, motion is caterpillar, either
letter-conserving (T1) or letter-changing (T2, T3).
(b) **Letters during caterpillar motion:** with letter-conserving moves, letters are conserved per object only when
the objects cannot pass (T1). With letter-changing moves, exact conservation is possible (T2), but it uses caps.
Caps are identical letters paired by order, so they cannot pass each other.
(a)–(c) below generalise beyond the two classes only heuristically.
(c) **Protection:** a conserved structure (Krylov fragmentation) works (T2). An on-site symmetry cannot do it for
n ≥ 5 (round 4 lemma B). Energetics fails at contact (T3, T4).
(2′) is never reached: in every protected construction the labels are frozen, and in every passing one they are not
protected.
(d) See T5.

## 1. T1: letter-conserving caterpillar dynamics is a trace monoid [proved]

*Setting.* Site alphabet Σ = {0} ⊔ Σ′ (|Σ′| = 3 at d = 4). The low-energy manifold contains every word, and the
first-order dynamics is a sum of adjacent transpositions xy ↔ yx for (x, y) in a symmetric relation I, with any
nonzero amplitudes. Signs, phases and π flux on passing loops are all allowed. This is the caterpillar class with
conserved letters: an object moves and passes only by letters swapping with neighbours.

*Krylov structure.* By construction, the move-graph components are the trace classes of M(Σ, I). Projection lemma
[recalled: Cori–Perrin; Diekert, *Combinatorics on traces*]: two words lie in the same class iff their projections
onto every dependent pair {x, y} (including x = y) agree. `t1_traces.py` checks this against BFS for all 8 relations
on 3 letters and all words up to length 7.

*Mobility.* A letter x with (x, 0) ∉ I keeps the projection onto {0, x} fixed. On an open chain the number of
background sites to its left is then invariant, so x is immobile. Mobile objects therefore use only letters that
commute with 0, and the invariant of a configuration is (#0, trace of its Σ′-projection). One consequence: in this
class objects are **not spatially bound**. Background can move between any two letters, so an "object" is only a
factor of the squeezed trace, as in t-J_z.

*Theorem T1.* Let W be a set of label traces that pairwise commute (uv ≡ vu, so the objects can pass) and are
protected (the invariant of any finite configuration determines the multiset of labels, including how many objects
there are). Then |W| ≤ #(dependent pairs incl. diagonal) ≤ 6. With Duboc's theorem, |W| ≤ α(I) ≤ |Σ′| = 3.

*Proof.* Take a dependent pair p. The projections π_p(w), w ∈ W, pairwise commute in the free monoid {x, y}*. The
nonempty ones are therefore powers of one primitive word z_p (Lyndon–Schützenberger; commutation is transitive on
nonempty words). For a configuration of objects w_1 … w_N in any order, π_p = z_p^{Σ_i e_p(w_i)}. So the invariant is
the additive vector Σ_i e(w_i) ∈ ℕ^D. Suppose the vectors {e(w)} satisfy an integer relation. Its positive and
negative parts are two different multisets with the same invariant, which is content transfer or merging. So
protection forces linear independence, and |W| ≤ D. ∎ Duboc's theorem [recalled] says that two connected commuting
traces either are powers of a common root or have mutually independent alphabets. That gives |W| ≤ α(I), the largest
set of pairwise independent letters.

*Check (`t1_traces.py 5`, `log_t1_L5.txt`).* For each of the 8 relations, a branch-and-bound search over all traces
of length ≤ 5 finds the largest commuting set with independent exponent vectors. It is always α(I) (1, 2, 2, 2, 2, 2,
2, 3), realised by single letters. [numerical]

*Reading.* Word labels in this class are either frozen (dependent letters: the squeezed word is conserved, with the
t-J_z / pair-flip structure) or not protected (commuting letters: letters move freely between objects). Neither the
amplitudes nor the fermionic sign changes the connectivity. A loophole is protection by exact destructive
interference (caging), which the move graph does not see. It needs fine tuning and is not studied here.

## 2. T2: caps + messengers, exact protection with frozen order (`candidates/r5_pass_capmsg.py`)

Letters 0, C (cap), D (body), X (messenger). Moves: C0 ↔ XC, 0C ↔ CX, DX ↔ XD; energy μ per X.
*Exactness [proved].* No rule creates, destroys or reorders C or D. D never meets 0 or crosses C. X never leaves the
segment between paired caps. "C0" occurs only at right caps and "0C" only at left caps, so the end moves cannot act
anywhere else. Hence the sequence (k_1, k_2, …) of body counts of consecutive objects is invariant for any amplitudes
and signs. Labels k ∈ ℕ are unbounded, and each object moves: an X emitted at one cap, carried through k D's and
absorbed at the other cap translates the object by one site. *Checked* by BFS on the literal bond (open chains,
L = 12–15, two and three objects): one label sequence per component (`log_capmsg.txt`).
*Effective model [numerical].* For μ ≫ t the object hops with t_eff(k) = t²t_x^k/μ^{k+1} (order k + 2). Fit of the
lowest band in the literal single-object Krylov sector, ratio t_eff(fit)/t_pert:

| μ | k = 0 | 1 | 2 | 3 |
|---|---|---|---|---|
| 8 | 0.9707 | 0.9836 | 0.99935 | 1.0155 |
| 16 | 0.9923 | 0.9960 | 0.99996 | 1.0039 |
| 32 | 0.9981 | 0.9990 | 1.000000 | 1.0010 |

The deviation falls by about 4 when μ doubles (∝ μ⁻²). Resonant messengers (μ ~ t) make motion first order, but the
bandwidth still falls with label size: at μ = 2, W = 0.69, 0.41, 0.25, 0.17, 0.12 for k = 1…5; at μ = 4 it falls by
about 3.7 per unit of k; μ = 1 decays more slowly (L ≤ 13, objects grow).
*Why it fails.* Caps are identical letters paired by order, so two objects can never exchange order. By O1's "cannot
pass" case the labels are frozen and exactly degenerate: no label liquid and no c from labels. All four letters
are used. Passing would need a second cap species, or body letters that can sit inside a foreign object, i.e. more
letters [heuristic].

## 3. T3: the two-lane road (`candidates/r5_pass_lanes.py`)

Hard-core particles on a two-leg ladder (site = rung, 0/T/B/D), Jordan–Wigner signs (s = −1) or bosons. Diagonal
energy: −J per leg pair and per diagonal pair, U per doubly occupied rung. For U → ∞ a run of k nonempty rungs has
energy −J(k − 1) for every lane word, so lane changes (rung hops) are real moves and each object is a
lane paramagnet: the brief's "two-lane road". First-order move graph (`lanes_checks.py`, exact):
* isolated run k = 2, 3, 4: component = the 2^k lane words; **no translation at first order** (needs order k);
* runs (2, 3) at gap 1: run contents (1,4), (2,3), (3,2), (4,1) all reachable at first order. A particle at a run
  end hops into the one-rung gap: it loses one bond and gains one, so the move is resonant. This is content
  transfer. At gap 2 the contents are frozen at first order.
* The literal ED (L = 7, N = 4, all 288 face levels) agrees with E₀ + t·eig(PVP) with error/t² = 12.3, 12.4, 12.6, 14.4 at
  t = 0.04, 0.02, 0.01, 0.005 [numerical].
So the leading label-changing process is content transfer at first order. Passing, which needs translation, comes
only at order ≥ k. This is the real-process version of round-4 W3. *General reason [proved, first order at an exactly degenerate face; contacts costing O(t) are not covered]:* if the vacuum pair
(0,0) is inert, an object can only advance by a move on the bond (end, empty site). The same 2-site pattern occurs
when another object sits one site further on, and the move is resonant there unless
e(y′, b) − e(0, b) ≠ e(y′, 0) − e(0, 0) (a contact energy). Contact energies that block this also keep objects from
touching at first order, and touching is a prerequisite for passing through an overlap.

## 4. T4: exhaustive search in the two-lane class (`lanes_search.py`, `lanes_search2.py`)

Class: diagonal NN energy e(x, y) invariant under reflection and lane swap (7 orbits; e(00) = 0, others in
{−1, 0, 1, ∞}), plus label-blind particle hops (rung, leg, diagonal; each on/off). Resonant moves at the face are
effectively range-4 constrained hops, so this is broader than "NN-constrained" hopping. Objects are runs of nonempty
rungs, and the label is the particle number. Tests on open padded ladders: mobile(k) (a lone top block reaches its
translate); exchange(a, b) (the configuration with contents in reversed order is reachable); protect(a, b) (every
two-run configuration has contents {a, b} and none has ≥ 3 runs).
* Labels {1, 2, 3} (13 824 models, `log_lanes_search.txt`): (mobile, exchange, protect) = (F,F,F) 11 064,
  (F,T,F) 1376, (T,T,F) 1384. **No model protects all pairs, and none exchanges and protects** [numerical].
* Labels {2, 3, 4} (13 824 models, `log_lanes_search2.txt`): (F,F,F) 2792, (F,F,T) 9296, (F,T,F) 352, (T,T,F) 1384.
  Labels are protected only when blocks are immobile and cannot exchange. **No model is mobile and protected, and
  none exchanges and protects** [numerical, exhaustive in the class; components capped at 2·10⁴ states, which
  can only overstate protection].
Signs do not enter (connectivity only), so the result holds for bosons, fermions and any π flux.

## 5. T5: what the effective label model would be

If objects did pass resonantly with label-blind amplitudes and a fermionic sign on every passing loop, O1's
hypothesis fails in the way its evasion 1 describes. The model has an exact U(n), and like labels are Pauli-excluded
from symmetric orbital states. The label sector is SU(n)-symmetric (Hubbard / t-J type), with c = n (1 charge +
SU(n)₁) at incommensurate filling [recalled + heuristic; round-4 hierarchy shows slow labels keep it]. With two open
lanes (two bands) possibly up to 2n [speculation]. "n species passing freely = n decoupled Luttinger liquids" needs U(1)^n with no
inter-species interaction. Label-blindness does not remove the interactions; it makes them SU(n)-symmetric, which
gives the same count c = n unless an umklapp or commensurate locking at equal content intervenes (n = 2 at equal
content locks, round-4 §3). Species with label-dependent self-energies (block lengths) are expelled beyond a window
of O(J_label) (round-4 P1). So T5 is the target, and nothing in §1–§4 reaches it.

## Requirements (1)–(3)

| Construction | (1) protected growing set | (2) exchange ~ label-diagonal | (2′) like not preferred | (3) no locking | n at fixed d = 4 |
|---|---|---|---|---|---|
| caps + messengers (T2) | **yes, exact, unbounded** [proved] | no: order frozen [proved] | moot (frozen, degenerate) | — | label = k; velocity t²t_x^k/μ^{k+1} (virtual) or falling with k (resonant) |
| two-lane road (T3) | no: content transfer at first order [numerical, mechanism proved] | — | — | — | — |
| two-lane class (T4) | no model with protection + exchange [numerical, exhaustive] | — | — | — | — |
| letter-conserving caterpillar (T1) | only ≤ 3 single-letter species pass and stay protected [proved] | yes for those | yes with fermionic sign | SU(4)-type ceiling c ≤ 3 | none |

## Response to the round-5 adversary (PP1)

(a)–(b): no construction here has both real overlap configurations and labels conserved by the literal bond. T2
conserves labels on the full sparse H (Krylov check on the literal bond) but has no overlap. T3 has real lane moves,
and its labels are not conserved (checked on the literal bond's first-order move graph, with an ED match). (c) No
passing loop exists in any protected construction, so there is no cycle test to report. (d) T2's family is the label
k of one fixed bond; its self-energies converge in k (exponentially for μ ≫ t), but the order is frozen, so P1 is
moot. (e) and (f) are not reached.

## Response to the round-5 adversary, passing items (PA1–PA4)

* PA1 (scope): accepted. The verdict now names the two classes and the first-order, exactly degenerate setting.
  Constrained transposition dynamics (hard contacts) can have non-trace invariants such as the Z₃∗Z₃ word of round-4
  HI3. T1 does not cover them, and T4 covers them only in its two-lane diagonal-energy class. The membership
  paragraph is tagged heuristic.
* PA2: stands (independent rebuild of T2). No change.
* PA3: "up to 2n with two lanes" is tagged speculation.
* PA4: T3's general reason is tagged first order at an exactly degenerate face. Higher-order virtual letter-changing
  processes generate range-3 letter-conserving rewrites (abc ↔ cba) that leave the trace class. They are not
  covered.

## Open

* **The O(t)-overlap (Hubbard-type) regime for extended objects**, where nothing is degenerate. This is the most
  natural remaining route and is untouched here.
* Letter-changing rewriting systems with passing (beyond T1, the T4 class, and the cap structure). §2–§3 suggest a
  membership obstruction: a move sees two sites and cannot tell which object a letter belongs to. I did not prove
  it.
* Protection by exact destructive interference (caging) or by non-product (entangled) low-energy manifolds.
* Energetic protection broken only at high order, with content transfer slower than passing. T3 shows the
  opposite ordering in the natural model.

## Files

`t1_traces.py` (log_t1_L5.txt, data_t1_L5.json) · `capmsg_checks.py` (log_capmsg.txt) · `lanes_checks.py`
(log_lanes_checks.txt) · `lanes_search.py` (log/data_lanes_search; run with cap 40000) · `lanes_search2.py`
(log/data_lanes_search2; cap 20000) · candidates `../../candidates/r5_pass_capmsg.py`, `../../candidates/r5_pass_lanes.py`.
