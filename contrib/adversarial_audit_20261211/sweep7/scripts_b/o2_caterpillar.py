# d=4 alphabet 0(background),C,A,B. NN (R=2) off-diagonal moves: |0C><->|CA| (left end), |AC><->|C0| (right end).
# Lambda = {w1=CAAAAAAC, w2=CAAABAAC} (s=8), D(Lambda)={4} (relative). Check: w1 reaches its own translate by 1 with no
# move window ever meeting the absolute D-site of the current w1 copy (tracked as left C + 4)... and w2 never translates.
from collections import deque
moves = {('0','C'):('C','A'), ('C','A'):('0','C'), ('A','C'):('C','0'), ('C','0'):('A','C')}
def nbrs(s):
    for j in range(len(s)-1):
        k = (s[j], s[j+1])
        if k in moves:
            t = list(s); t[j], t[j+1] = moves[k]; yield ''.join(t), (j, j+1)
L = 20
def run(w, p0, smin=8, smax=9):
    start = '0'*p0 + w + '0'*(L-p0-len(w)); seen = {start: None}; q = deque([start]); touched_B = False
    while q:
        s = q.popleft()
        for t, win in nbrs(s):
            ln = t.rfind('C') - t.find('C') + 1
            if not (smin <= ln <= smax): continue   # stay within lengths s, s+1 (one caterpillar step)
            if t not in seen: seen[t] = s; q.append(t)
    return start, seen
w1, w2 = 'CAAAAAAC', 'CAAABAAC'
for w in (w1, w2):
    start, seen = run(w, 5)
    targets = ['0'*(5+k) + w + '0'*(L-5-k-len(w)) for k in (-2, -1, 1, 2)]
    print(w, 'reachable translates by', [k for k, tgt in zip((-2,-1,1,2), targets) if tgt in seen],
          '| B-site value constant in all reached configs:', len({s[9] for s in seen}) == 1 if 'B' in w else 'n/a',
          '| #configs', len(seen))
# windows used on the w1 path +1: list them and check none contains the D site of w1 (offset 4 from left C) before/after
start, seen = run(w1, 5); tgt = '0'*6 + w1 + '0'*(L-6-len(w1))
path = [tgt]
while seen[path[-1]] is not None: path.append(seen[path[-1]])
path = path[::-1]
for a, b in zip(path, path[1:]):
    diff = [i for i in range(L) if a[i] != b[i]]; lc = a.find('C')
    print(a, '->', b, 'changed sites', diff, 'D-site of current word', lc+4)
