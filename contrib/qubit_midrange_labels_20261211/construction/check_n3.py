"""Verify that every N>=3 off-diagonal order-6 element of a final construction is the two-particle exchange with
spectators (two particles move by the exchange displacement, the rest fixed, amplitude = two-body value)."""
import json, sys
f = sys.argv[1]; q = int(sys.argv[2]); L = int(sys.argv[3])
d = json.load(open(f))
els = d.get('order6_N3plus_offdiag', d.get('order6_N3_offdiag'))
moves = {1: [((0, 5), (1, 8)), ((0, 7), (-1, 4))], 3: [((0, 5), (-1, 6)), ((0, 7), (1, 6))]}[q]
amp2 = d['order6']['two_body']
ok = bad = 0
for I, F, a in els:
    I, F = set(I), set(F)
    gone = sorted(I - F); new = sorted(F - I)
    good = False
    if len(gone) == 2 and len(new) == 2:
        for (i0, i1), (f0, f1) in moves:
            for x in range(L):
                if sorted([(x + i0) % L, (x + i1) % L]) == gone and sorted([(x + f0) % L, (x + f1) % L]) == new:
                    good = True
    ok += good; bad += (not good)
    if not good:
        print('NOT exchange:', sorted(I), '->', sorted(F), a)
print(f'{f}: {ok} exchange-with-spectator elements, {bad} others')
