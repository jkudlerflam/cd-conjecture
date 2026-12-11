# Sweep 10 / b: midrange round 3, midrange_scoring DMRG, d8 chiral toy calibration (skeptic agent; scripts in scripts_b/)

Summary: item 75 absorbed in the midrange README, but the new midrange_scoring DMRG model omits the K8 term; adding it
in own ED destroys fixed residue composition at q=1. The DMRG "balanced" reference misses a lower permutation. Item 73
not absorbed. Toy calibration survives own iDMRG, with an error-bar gap.

* Item 75: fixed in README items 14, 16, 19–20 and verdict (m=3 only clean; q=1/m=4 phenomenological). Leftover "next"
  bullet still asks for the L=20 K8 check.
* midrange_scoring DMRG (occmodel.py, occblock.py, ed_open.py): only two-body moves with m conserved U(1) residue counts;
  NOTES never mention K8. Own ED all compositions, q=1, open L=48, N=6, J=J2=0.1 (dim 1,107,568): without term E=0.190370,
  100% (1,2,2,1); with ±(2/3)J K8 term E=0.188403, weights (2,1,2,1) 49%, (1,2,1,2) 34% (+) or (1,2,1,2) 83% (−).
  Composition not a good quantum number at q=1. At L=32 N=4 the 1111 sector is untouched.
* Validation reproduced (own bitmask ED, ≤5e-9): q=1 L=32 1111 J=0.1 0.432113033; q=1 L=48 0303 J=1 −3.42787306; q=3 L=36
  222 J=0.1 0.47408578; q=1 L=48 2111 J=0.25 −0.41843448.
* "Balanced" reference: on open chains permutations differ: 1212 0.194471 (reference), 1221 0.190370, 2211 0.194617,
  2112 0.200644. Spread 0.010 exceeds the table's 2112−1212 gap 0.006; ALLMIX ring winner 135 not run at L=54.
* DMRG convergence: two-point χ ladders; E moves 2.8e-3 (q=1 L=64 J=0.1), 3.1e-2 (J=1), 1.4e-2 (L=96) plus 1.2e-2
  extrapolation. results_table prints c_mid 11.1 (q=1), 12.1 (q=3) > m without caveat (controls 1.9–2.2).
* Item 73: not fixed (nscaling README unchanged since 59e7b128; claims 9–10 still t_c ≈ 10^{−0.6n²}).
* Toy band and q table: survives (q(φ) to 3 decimals; free energy −0.516082).
* Two-seed branch selection: survives at φ=0.2, q=0.271, V=−1.5 (own TeNPy iDMRG, three cold starts, all locked, E(χ=128)
  −0.6243595, E∞ ≈ −0.6243657 vs −0.6243670; L=16 ED convex in N down to V=−2.5).
* g_c(q) table: gap. q_c(−1.5) ≈ 0.27 rests on ΔE∞ = 3e-6, comparable to the 1/ξ² extrapolation correction; honest
  bracket (0.20, 0.34), ratio 2.2–3.6, not 3.1±0.3. Some points single-χ; unlocked (0.45, −1.5) E=−0.6139 looks stuck.
