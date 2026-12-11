#!/bin/bash
# Checkpoint/resume test: full ladder in one go vs. the same ladder interrupted after the first chi and resumed.
set -euo pipefail
S=contrib/typhon_chiral_c_20261211/chiralc.py; R="$TYPHON_RESULTS"; C="$R/../ckpt_smoke.pkl"
python $S run n2e4 --L 24 --lams 0,0.1 --chis 32,64 --out "$R/full.jsonl"
python $S run n2e4 --L 24 --lams 0,0.1 --chis 32 --ckpt "$C" --out "$R/part1.jsonl"
python $S run n2e4 --L 24 --lams 0,0.1 --chis 32,64 --ckpt "$C" --out "$R/part2.jsonl"
python - "$R" <<'PY'
import json,sys
R=sys.argv[1]
rd=lambda f:[json.loads(l) for l in open(f"{R}/{f}") if '"lam"' in l]
a={(r["lam"],r["chi"]):r for r in rd("full.jsonl")}; b={(r["lam"],r["chi"]):r for r in rd("part2.jsonl")}
assert set(a)==set(b)==set((l,c) for l in (0.0,0.1) for c in (32,64)), (set(a),set(b))
for k in sorted(a):
    print(k, a[k]["E"], b[k]["E"], abs(a[k]["E"]-b[k]["E"]), a[k]["dc"], b[k]["dc"])
    assert abs(a[k]["E"]-b[k]["E"]) < 1e-6
print("RESUME OK")
PY
