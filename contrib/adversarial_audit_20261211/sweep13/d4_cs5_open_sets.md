# Sweep 13: the 3 open d=4 4-label sets from CS5 / item 88 (skeptic agent + my own replay, 13:55–14:05 UTC)

Context: after ledger item 88, the d=4 adversary (ATTACK.md CS5, 06ba56eb) showed that 27 of the 30 surviving 4-sets merge by BFS at OBC L = 16. Three sets needed L = 20, where BFS is infeasible.

Method:
- The relations preserve length, so being in the same OBC component at length L means being equal in the monoid.
- Knuth–Bendix completion with a cap on rule length (`kb.py`) gives normal forms. Every rule it produces is a true monoid equality, so equal normal forms prove a merge, even if the completion is cut off.
- `kbpath.py` expands the rewrites into single-bond moves. `verify.py` checks each step independently: exactly one adjacent pair changes, and the old and new pairs lie in the same nontrivial class.
- I reran `verify.py` myself on all three paths. A corrupted path is rejected.

| set | classes | words (L = 20) | result |
|---|---|---|---|
| {0122,0133,1222,1333} | {01,10,23,32},{12,21},{13,31} (item F's fusion monoid) | 1222·1333³·0000 vs 0122·0133⁴ | merged, 153 moves, normal form 00000001111111333333 |
| {0113,0231,0323,1131} | {02,10},{03,12},{11,22},{21,30} | 0323·1131³·0000 vs 0113·0231⁴ | merged, 2935 moves (needs rules of length 14) |
| {0123,0132,1232,1323} | {01,10,22,33},{12,31},{13,21} | 1232·1323³·0000 vs 0123⁴·0132 | merged, 222 moves |

Consistent with this, no representation into transformation monoids on ≤ 4 points that satisfies the class relations separates the words of the second or third set (`hom.cpp`).

**Verdict:** all 30/30 audit-88 sets die at 4–5 objects: 27 by BFS at L = 16 (the thread's adversary) and 3 by verified rewrite paths at L = 20 (here). The overlap_r6 negative ("no ≥ 4 protected passing label set") is restored within the searched classes, once the wording is changed from "0 survive ≥ 3 objects" to "every hit breaks at ≤ 3 objects or merges at 4–5 objects".
