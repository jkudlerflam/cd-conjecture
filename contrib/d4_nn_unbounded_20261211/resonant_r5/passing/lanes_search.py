"""Exhaustive search, two-lane road class (d = 4 rung letters 0, T=top, B=bottom, D=both).
First-order (resonant) dynamics of a classical face: diagonal NN energy e(x, y) (16 values, constrained by
reflection x<->y and lane swap T<->B to 7 orbits, e(00) = 0, values in VALS, inf = forbidden), and label-blind
particle hops (rung, leg, diagonal; each class on/off).  P V P connects configurations with equal energy.
Objects = runs of nonempty rungs; label = particle number of the run (block length for one-lane blocks).
For each (e, moves) we test on an open ladder (padded with empty rungs):
  mobile(k):  the resonant component of a lone k-particle top block contains its translate by +1;
  pass(a,b):  component of [top block a] gap [top block b] contains a 2-run configuration ordered (b, a);
  protect(a,b): every 2-run configuration in that component has particle counts (a,b) or (b,a), and no
                configuration has >= 3 runs or a 2-run split with other counts.
Usage: python lanes_search.py  -> log_lanes_search.txt, data_lanes_search.json"""
import itertools, json, sys
from collections import deque

INF = 10 ** 6
VALS = [-1, 0, 1, INF]
ORB = {}  # pair -> orbit index
letters = range(4)  # 0, T=1, B=2, D=3
sw = {0: 0, 1: 2, 2: 1, 3: 3}
orbits = []
for x in letters:
    for y in letters:
        if (x, y) in ORB: continue
        o = len(orbits); orbs = {(x, y), (y, x), (sw[x], sw[y]), (sw[y], sw[x])}
        for p in orbs: ORB[p] = o
        orbits.append(sorted(orbs))
# orbit 0 is (0,0)
NO = len(orbits)


def top(c): return c & 1
def bot(c): return (c >> 1) & 1
def mk(t, b): return t | (b << 1)


def energy(cfg, e):
    return sum(e[ORB[(cfg[j], cfg[j + 1])]] for j in range(len(cfg) - 1))


def moves(cfg, mv):
    """label-blind particle hops; mv = (rung, leg, diag)."""
    L = len(cfg)
    out = []
    for i in range(L):
        c = cfg[i]
        if mv[0] and c in (1, 2):
            n = list(cfg); n[i] = 3 - c; out.append(tuple(n))
        if i + 1 < L:
            d = cfg[i + 1]
            if mv[1]:
                for lane in (0, 1):
                    a = (c >> lane) & 1; b = (d >> lane) & 1
                    if a != b:
                        n = list(cfg); n[i] = c ^ (1 << lane); n[i + 1] = d ^ (1 << lane); out.append(tuple(n))
            if mv[2]:
                for lane in (0, 1):  # particle at (i, lane) <-> (i+1, other lane)
                    a = (c >> lane) & 1; b = (d >> (1 - lane)) & 1
                    if a != b:
                        n = list(cfg); n[i] = c ^ (1 << lane); n[i + 1] = d ^ (1 << (1 - lane)); out.append(tuple(n))
    return out


def component(start, e, mv, cap=40000):
    E0 = energy(start, e)
    if E0 >= INF // 2: return None
    seen = {start}; q = deque([start])
    while q:
        c = q.popleft()
        for n in moves(c, mv):
            if n in seen: continue
            if n[0] != 0 or n[-1] != 0: continue  # keep padding empty
            if energy(n, e) == E0:
                seen.add(n); q.append(n)
                if len(seen) > cap: return seen
    return seen


def runs(cfg):
    R = []; cur = 0; inrun = False
    for c in cfg:
        if c:
            cur += top(c) + bot(c); inrun = True
        elif inrun:
            R.append(cur); cur = 0; inrun = False
    if inrun: R.append(cur)
    return R


def block(k, pos, L):
    cfg = [0] * L
    for j in range(k): cfg[pos + j] = 1
    return cfg


def test(e, mv, pairs=((1, 2), (2, 3), (1, 3)), K=(1, 2, 3)):
    res = {}
    for k in K:
        L = k + 6
        s = tuple(block(k, 2, L)); comp = component(s, e, mv)
        if comp is None: return None
        t = tuple(block(k, 3, L))
        res[f'mobile{k}'] = t in comp
    for a, b in pairs:
        L = a + b + 2 + 6
        cfg = [0] * L
        for j in range(a): cfg[2 + j] = 1
        for j in range(b): cfg[2 + a + 2 + j] = 1
        comp = component(tuple(cfg), e, mv)
        if comp is None: return None
        passed = False; protect = True; maxr = 0
        for c in comp:
            R = runs(c); maxr = max(maxr, len(R))
            if len(R) == 2:
                if R == [b, a] and a != b: passed = True
                if sorted(R) != sorted([a, b]): protect = False
            if len(R) >= 3: protect = False
        res[f'pass{a}{b}'] = passed; res[f'protect{a}{b}'] = protect; res[f'size{a}{b}'] = len(comp)
    return res


if __name__ == '__main__':
    hits = []; n = 0; stats = {}
    for vals in itertools.product(VALS, repeat=NO - 1):
        e = (0,) + vals
        # single-occupied rungs must be allowed: e(0T) finite and e(TT) finite
        if e[ORB[(0, 1)]] >= INF or e[ORB[(1, 1)]] >= INF: continue
        for mv in itertools.product((0, 1), repeat=3):
            if not mv[1] and not mv[2]: continue
            r = test(e, mv)
            n += 1
            if r is None: continue
            mob = r['mobile1'] and r['mobile2'] and r['mobile3']
            key = (mob, r['pass12'] and r['pass23'] and r['pass13'], r['protect12'] and r['protect23'] and r['protect13'])
            stats[str(key)] = stats.get(str(key), 0) + 1
            if key[1] and key[2]:
                hits.append(dict(e=e, mv=mv, res=r))
                print('HIT', e, mv, r, flush=True)
    print('tested', n, 'orbits', orbits)
    print('stats (mobile123, pass all, protect all):', stats)
    json.dump(dict(stats=stats, hits=hits, orbits=[str(o) for o in orbits], VALS=VALS), open('data_lanes_search.json', 'w'), indent=1)
