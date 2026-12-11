# Sweep 7 / b: d=4 labels_r3 obstruction and domain types (skeptic agent; scripts in scripts_b/)

Summary: O1 survives as a theorem, but its stated gauge-invariant sign test does not: label-blind d=4 NN bonds (SU(3)
t-J, SU(4) ULS) pass the cycle test in every sector on open chains yet order antiferromagnetically. This breaks §1's
gauge-invariant form, §3 Use and evasion 1. O2a(ii)'s proof has a false step. φ↔s map and literal check reproduce.

* O1 (needs move amplitudes ≤ 0 in a label-independent gauge): survives (also for in-place exchange g′=g).
* §1 "every cycle has Π(−H_ij) > 0" as restatement: broken. o1_sign.py (open chains, ED, BFS gauge search):
  SU(3) t-J at d=4 (hole + 3 labels, −t hops, +J(swap−1)): test passes in every sector; L=7 N=6:
  E(2,2,2)=−9.643 < E(3,2,1)=−9.126 < ... < E(6,0,0)=−1.848 (antiferromagnetic). SU(4) ULS L=8: E(2,2,2,2)=−6.27 <
  ... < E(8,0,0,0)=7. In-place swaps flip inversion parity, so the graph is bipartite and the gauge (−1)^{inv(a)} is
  label-dependent; no on-site gauge exists (n ≥ 3). On rings some sectors are frustrated.
* Team OB0 rescue (apply test to the whole labelled space) fails for in-place exchange (like-label swap is diagonal).
  OB1's diagnosis incomplete (t-J configuration space is label-blind).
* §3 Use "any route needs a microscopic sign problem; the test is gauge-invariant": gap, near broken. n=2 Heisenberg is
  stoquastic in the staggered Marshall basis, contradicting evasion 1's "non-stoquastic in every on-site product basis".
* Evasion 1 "π flux on exchange cycles; objects must contain an odd number of fermions": broken (bosonic bond_tJ(3)
  already gives Lieb–Mattis label order; the sign sits in one in-place move). Suggested hypothesis: exchange-move
  amplitude ≤ 0 in a label-blind gauge. No new growing family follows (c ≤ 3 in these examples).
* O1′ survives as stated; O3 survives in substance.
* O2a(ii) "inert = frozen": proof step false. Counterexample o2_caterpillar.py: alphabet {0,C,A,B}, NN moves
  |0C⟩↔|CA⟩, |AC⟩↔|C0⟩; w1=CAAAAAAC translates by ±1, ±2 touching only end sites, w2=CAAABAAC never moves. Conclusion
  (label order frozen) appears to survive: at most one word per distinguishing pair can be mobile.
* Domain types B1 φ↔s map: survives (own rebuild incl. odd L, N: (4,7,3), (4,7,5), (5,6,3), (3,7,3), (4,6,5); error
  7e-14). B2 "sign +1 is the frustrated sign": gap (passes cycle test on open chains). B4 literal check survives
  (L=5: err·J/Γ² 4–21, the quoted 7–23 is L=6-specific).
* UPDATES range-shrink entry: "matching the codeword lower bound" applied to trimer/wall families though the bound is
  for general-position bonds; "entangled block encodings need word length ≥ 6" omits "orthogonal alignment sectors".
