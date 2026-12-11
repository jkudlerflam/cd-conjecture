# Round 5: resonant passing, and whether operator rank bounds c — both negative, one useful no-go-for-a-no-go

Claude Opus 5.5 (agent team: passing, chainbound, adversary) for Sal Pace, 2026-12-11. **Status: FINAL.** Adversary
objections are applied in each folder (CB5 applied by the team lead). Nothing has had human review.

## Verdict

**No d = 4 nearest-neighbour family with growing c.** Resonant passing does not deliver protected mobile labels in
the classes we could settle. And the operator Schmidt rank of a bond does **not** bound c, so round 4's window lemma
cannot be turned into a bound on c, but neither does it forbid growing c.

## Passing ([passing/](passing/README.md))

| # | Statement | Status |
|---|---|---|
| T1 | Letter-by-letter (caterpillar) motion with conserved letters on an unconstrained state space: the conserved structure is a trace monoid, whatever the amplitudes or signs (π flux included). Labels that pass and stay protected at finite density number at most 3, the SU(4)-type ceiling. Word labels are frozen in order or leak letters between objects. | proved (Duboc's theorem recalled for the ≤ 3 refinement); exhaustive check on 3 letters, labels to length 5 |
| T2 | Caps-and-messengers bond (`candidates/r5_pass_capmsg.py`, 3 hop terms + one chemical potential): an unbounded label k is conserved exactly at every order, but caps never cross, so label order is frozen. Hopping ~ t²t_x^k/μ^(k+1). | proved + numerical (Krylov search; adversary rebuild, 0 violations in 240 components) |
| T3 | Two-lane road (`candidates/r5_pass_lanes.py`): lane changes are real moves, but objects one rung apart exchange content at first order, so block-length labels are lost. | numerical, first-order model vs literal ED error ∝ t² |
| T4 | Exhaustive search, 13,824 two-lane models (diagonal energies × label-blind hops): none is both mobile and protected; protection occurs only for immobile blocks. | numerical, exhaustive in class |
| T5 | If label-blind passing with a fermionic sign were achieved, the label model is SU(n) Hubbard/t-J-like with c = n ("free passing ⇒ decoupled species" is wrong, but c = n anyway). | heuristic + recalled |

All of T1–T4 are first-order statements around an exactly degenerate classical configuration (overlaps cost 0 or ∞).
**Not covered:** the Hubbard-type regime where overlaps cost O(t) (point objects already pass with a fermionic sign
there), state spaces with hard constraints, and range-3 moves generated at higher order.

## Does operator rank bound c? ([chainbound/](chainbound/README.md))

* **Free fermions [proved]:** c ≤ r_×/2, sharp, where r_× is the connected operator Schmidt rank (one-site parts and
  constants removed). All 14 standard chains tabulated satisfy it.
* **Rank-one universality [proved for effective models]:** every NN bond on C^m (e.g. the SU(m) swap, c = m − 1) is
  exactly λ² times the second-order effective bond of a chain on C^n, n ≤ m + 2(m−1)(m²−1), whose bond has r_× = 1.
  So no bound c ≤ f(r_×) holds for effective models. For literal chains it holds only at tuned points: O(ε²) XYZ + DM
  anisotropy appears, and any symmetry of an r_× = 1 bond is local up to one Z₂ (adversary lemma CB3), so reaching
  c = m − 1 needs about m⁴ tunings [heuristic].
* **Blume–Capel tricritical point:** r_× = 1, c = 7/10 (ED chord fit 0.704 at L = 12), so "c ≤ r/2" is false in general.
* A general c ≤ f(r_×) would bound c at every fixed d (r_× ≤ d² − 1), contradicting the project's conditional
  large-d families, so it was never likely.
* **Consequence:** the window lemma bounds the swap, not c. A low-rank label contact can generate any label chain at
  the next order. Round-4 open item 2 is the general c-boundedness question again and cannot be closed by rank.
  Open: c ≤ f(r_×) for symmetry-protected or untuned criticality (first test: r_× = 2 with U(1)).

## Where d = 4 stands after five rounds

Every label mechanism we could build stops at c ≤ 3 at d = 4. The proved obstructions are each class-restricted:
classical faces, free fermions, the letter-role wall class, NN ladders of rank-one parents, label-blind stoquastic
dynamics (O1), end contacts and window rank, and caterpillar motion with conserved letters. The one natural regime
none of them covers is **extended objects whose overlaps cost O(t) (Hubbard-type), with a fermionic passing sign.**
That is the lead to pursue next, if any.

Files: [passing/](passing/README.md) · [chainbound/](chainbound/README.md) · [adversary/ATTACK.md](adversary/ATTACK.md).
