# Sweep 5 / c: order-4 final, qubit_midrange_labels, d=4 round 2, period-2 qubit (skeptic agent; scripts in scripts_c/)

Summary: no headline numbers broke; two sweep-4 items fixed. Remaining gaps: grading assumption only in ANALYTIC, two
FINAL READMEs ignore their adversary, a qubit_emulation "any range" heuristic is contradicted by the midrange jet, and
the period-2 D formula assumes J_o = J_e.

* Order-4: README no longer claims the loophole closes (fixed). Arithmetic: X3 = e²(q'−3), X4 = e²(q'−1), so
  √(3c3/2)+√c4 ≥ 2. Grading assumption added to ANALYTIC §3 but not to README §2 or Theorem 2(b); ANALYTIC still says
  grading-breaking jets give "only one-body ε⁷ hops", contradicting sweep 4's ε⁶ two-body N-changing terms. MICROED §4
  now has the single-L caveat, README §3 and REPORT §9.243 do not. §1.2 scope fixed. REPORT §9.243 tags fine; UPDATES
  untagged "exactly c3 D3 + c4 D4". README §4.3 leaves the ε⁸ label question open one layer down.
* Midrange (WIP): kinematics minimal direct exchange span q=1: 9, q=3: 8 reproduced (own enumeration); covers single
  direct terms only; q=1's 9 is outside the folder's 4–8 window and equals the exact-compiler range. direct.py ε⁶ jet:
  exact two-body exchange at ε⁶, but induces ε⁷ N-changing and ε⁸ residue-changing terms (0.5–3) at q=1 L=16, q=3
  L=15: labels mobile at ε⁶ but not conserved at ε⁸. direct_q3_L13 is aliased. Two-body threshold J_b = √(8/3)t
  reproduced (own solver; sign −1 converges like 1/L: 1.7958→1.6438 at L=64–800). q=3 √(152/35)t is the K=0 value
  only; global threshold at K=π for Js/J = −1, −2.
* d=4 r2: zigzag candidate file now exists; zz_literal.py agrees to 3.4e-14 (fixed). Zigzag lemma survives as scoped
  (single band over T-invariant vacuum); its "at any range" consequence is false beyond range 8 (midrange direct jet is
  a counterexample). "Mixing needs range 4" survives for bare terms; effective terms from lower-order range-3 not
  excluded. qubit_emulation §4 still says mixed strips are "lowest and unbound" though adversary Q1 shows binding at N=6
  ((0,3,3) at −0.42t/−0.31t); mixing README still "mixed-residue sectors lowest" vs adversary M1 (only two residues mix).
* period2_qubit negative: survives in its narrow stated class. D formula incomplete: own SW (open L=7) gives
  D = −(p_o d_e/J_o + p_e d_o/J_e)/4; at J_e=1.2 D=−0.0078 where README's formula gives 0. Complex d gives staggered
  momentum-π pairing, consistent. R3, R7 survive. The "doubling to d=4 c>3" remark omits the inter-copy pair-tunnelling
  caveat (item 40).
