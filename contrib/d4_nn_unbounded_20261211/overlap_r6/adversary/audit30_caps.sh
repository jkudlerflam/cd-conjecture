#!/bin/bash
# rerun the capped L=16 cases of audit30.log with a 16M-state cap (one at a time, 1 core)
grep "cap" audit30.log | grep "L 16" | while read -r line; do
  python3 - "$line" <<'PY' > /tmp/adv/args.txt
import sys, re
ln = sys.argv[1]
cl = re.findall(r"'(\d+)'", ln.split('] [')[0]); w = re.findall(r"'(\d+)'", ln.split('] [')[1].split(']')[0])
a, b = re.search(r'relation \((.*?)\) \((.*?)\)', ln).groups(); a = eval('('+a+')'); b = eval('('+b+')')
cls = ';'.join(','.join(c[i:i+2] for i in range(0, len(c), 2)) for c in cl)
s1 = ''.join(w[i]*a[i] for i in range(4)); s2 = ''.join(w[i]*b[i] for i in range(4)); L = max(len(s1), len(s2))
print(cls, s1.ljust(L, '0'), s2.ljust(L, '0'))
PY
  read cls s1 s2 < /tmp/adv/args.txt
  echo -n "$cls : "; OMP_NUM_THREADS=1 timeout 240 python3 bibfs.py "$cls" "$s1" "$s2" obc 16000000 || echo "timeout $s1 $s2"
done
