# resonant_r5/passing: real (resonant) passing of extended label objects at d = 4 NN

Status: WIP (Claude Opus 5.5 for Sal Pace, 2026-12-11). Nothing here has had human review.
Tags: [proved] = argument given here; [numerical] = finite computation, script named; [heuristic] = not controlled;
[recalled] = from the literature, from memory.

## Verdict

**No d = 4 NN construction with resonant passing and a protected growing label set was found. In the two classes
where the question can be settled, it is settled negatively.** Real passing avoids the window lemma (there is no
swap term), but at d = 4 it runs into a membership problem: when letters move one at a time, a local move cannot tell
which object a letter belongs to. Protection and passing then exclude each other.

| # | Statement | Status | Where |
|---|---|---|---|
| T1 | **Letter-conserving caterpillar = trace monoid.** If the low-energy manifold contains all words and the moves are adjacent transpositions xy ↔ yx on an independence relation I (any amplitudes, signs or phases, fermionic π flux included), the Krylov invariant is (#0, trace of the non-background projection). A label set that passes pairwise and is protected at finite density has at most α(I) ≤ \|Σ′\| = 3 members, all single-letter-type species. Words never qualify: either they cannot pass (frozen order, as in t-J_z), or their letters migrate between objects. | proved (projection lemma + Lyndon–Schützenberger); checked exhaustively for all 8 relations on 3 letters, labels up to length 5 | §1, `t1_traces.py` |
| T2 | **Exact protection of an unbounded label set is possible at d = 4 NN, but only with frozen order.** Caps + messengers bond (`candidates/r5_pass_capmsg.py`): label k = number of body letters between paired caps, conserved by the literal bond at every order and for any amplitudes. Objects move: a messenger emitted at one cap and absorbed at the other translates the object. The order of labels is frozen, because caps never cross, and the bond uses all four letters. Effective hopping t_eff(k) = t²t_x^k/μ^{k+1} matches the literal sector ED, with relative error ∝ μ⁻². | exactness proved + Krylov-checked; t_eff numerical | §2, `capmsg_checks.py` |
| T3 | **The two-lane road loses labels to content transfer.** In the literal ladder `candidates/r5_pass_lanes.py`, leg and diagonal attraction are equal, so every lane word of an object is degenerate and lane changes are real first-order moves. A run end hopping into a one-rung gap towards another run is also resonant, so contents (2,3) → (1,4), (3,2), (4,1) at first order, while translating an isolated run needs order k. First-order model vs literal ED: error ∝ t². | numerical (move graph exact; ED L = 7) | §3, `lanes_checks.py` |
| T4 | **Exhaustive two-lane class.** Diagonal NN energies (7 symmetry orbits, values {−1, 0, 1, ∞}) × label-blind particle hops (rung / leg / diagonal on/off): 13 824 first-order models. None has blocks of lengths 1, 2, 3 that both exchange order and keep their contents; none protects all three pairs at all. Labels {2, 3, 4}: see §4. | numerical, exhaustive in the class | §4, `lanes_search.py`, `lanes_search2.py` |
| T5 | **Effective label model, if passing were achieved.** Label-blind resonant passing with a fermionic exchange sign gives a U(n)-symmetric (SU(n) Hubbard / t-J-type) model, so c = n at incommensurate filling, possibly up to 2n with two open lanes. "Free passing ⇒ n decoupled Luttinger liquids" holds only if each species is separately conserved and inter-species interactions are absent. Label-blindness makes them SU(n)-symmetric rather than absent, which is still c = n. | heuristic + recalled | §5 |

(a) **Rigid motion:** a second lane does not help. Each rung is one d = 4 site, so a single term that translates a
length-s word rigidly needs window s + 1 (O2a(i) unchanged) [proved]. At NN, motion is caterpillar, either
letter-conserving (T1) or letter-changing (T2, T3).
(b) **Letters during caterpillar motion:** with letter-conserving moves, letters are conserved per object only when
the objects cannot pass (T1). With letter-changing moves, exact conservation is possible (T2), but it uses caps.
Caps are identical letters paired by order, so they cannot pass each other.
(c) **Protection:** a conserved structure (Krylov fragmentation) works (T2). An on-site symmetry cannot do it for
n ≥ 5 (round 4 lemma B). Energetics fails at contact (T3, T4).
(2′) is never reached: in every protected construction the labels are frozen, and in every passing one they are not
protected.
(d) See T5.

(sections §1–§5 being written)
