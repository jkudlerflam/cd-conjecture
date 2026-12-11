"""For each of the 30 4-sets listed by audit sweep 12 (all4_tight.log, FULL ... True): smallest period-2 abelian
relation among the labels (vacuum-relative, labels at even start), then bidirectional BFS (OBC) between the two
sides of that relation, padded to a common length.  Relation chosen to minimise L. Reports SAME (merge realised), DIFFERENT (exhausted) or cap."""
import sys, re, itertools, subprocess, numpy as np
sys.path.insert(0, '.')
from adv6 import apply_offdiag
lines = [l for l in open('../../../adversarial_audit_20261211/sweep12/scripts_d4r6/all4_tight.log') if 'FULL' in l and 'True)' in l]
def comps(n, k):
    if n == 1: yield (k,); return
    for i in range(k+1):
        for r in comps(n-1, k-i): yield (i,)+r
def bfs(h, w1, w2, cap=5_000_000):
    L = len(w1); A = {int(w1, 4)}; B = {int(w2, 4)}; fa = np.array(list(A)); fb = np.array(list(B))
    while len(fa) and len(fb):
        if len(A) > len(B): A, B, fa, fb = B, A, fb, fa
        _, dst, _ = apply_offdiag(fa, h, 4, L, False)
        new = set(np.unique(dst).tolist())
        if new & B: return 'SAME', len(A)+len(B)
        new -= A; A |= new; fa = np.array(sorted(new), dtype=np.int64)
        if len(A)+len(B) > cap: return 'cap', len(A)+len(B)
    return 'DIFFERENT', len(A)+len(B)
for ln in lines:
    m = re.search(r'\((\[.*?\]), \((.*?)\), True\)', ln); rep = eval(m.group(1)); words = [w.strip(" '") for w in m.group(2).split(',')]
    h = np.zeros((16, 16)); cls = {}
    for p, r in enumerate(rep): cls.setdefault(r, []).append(p)
    rel = []
    for mem in cls.values():
        for a in mem:
            for b in mem:
                if a != b: h[a, b] = -1.0
        for a, b in zip(mem, mem[1:]):
            for par in (0, 1):
                v = np.zeros(8)
                for w, sg in ((a, 1), (b, -1)):
                    v[(w//4)*2+par] += sg; v[(w%4)*2+(1-par)] += sg
                rel.append(v)
    _, sv, Vt = np.linalg.svd(np.array(rel)); F = Vt[(sv > 1e-9).sum():]
    def vec(w):
        v = np.zeros(8)
        for i, c in enumerate(w): v[int(c)*2+(i % 2)] += 1
        return v
    X = np.array([F @ (vec(w)-vec('0'*len(w))) for w in words]).T
    rk = np.linalg.matrix_rank(X, 1e-9); found = None; lens = [len(w) for w in words]
    cands = []
    for ka in range(1, 9):
        for a in comps(4, ka):
            for kb in range(1, 9):
                for b in comps(4, kb):
                    if any(x and y for x, y in zip(a, b)) or a >= b: continue
                    if np.abs(X @ (np.array(a)-np.array(b))).max() < 1e-9:
                        cands.append((max(np.dot(a, lens), np.dot(b, lens)), ka+kb, a, b))
    if cands: found = min(cands)[2:]
    out = f'{[ "".join(f"{p//4}{p%4}" for p in v) for v in cls.values() if len(v)>1]} {words} p2rank {rk}'
    if not found: print(out, 'no relation with <= 8 objects', flush=True); continue
    a, b = found
    s1 = ''.join(words[i]*a[i] for i in range(4)); s2 = ''.join(words[i]*b[i] for i in range(4)); L = max(len(s1), len(s2))
    s1 += '0'*(L-len(s1)); s2 += '0'*(L-len(s2))
    if L > 20: print(out, 'relation', a, b, 'L', L, 'too long', flush=True); continue
    r = bfs(h, s1, s2)
    print(out, 'relation', a, b, 'L', L, '->', r, flush=True)
