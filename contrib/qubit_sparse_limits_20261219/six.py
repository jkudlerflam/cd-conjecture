"""Exact enumeration for the six-letter trimer. Uses only the standard library."""
from collections import Counter
from itertools import product

R = 7
# 0, 1, A, B, X, W in this order.
BASE = [(b+h, h+b) for b in '01' for h in 'ABX']
BASE += [('A0', 'B1'), ('A1', 'B0'), ('WW', 'XA'),
         ('WX', 'WA'), ('AW', 'WB'), ('WX', 'BW')]
ABC = '01ABXW'
CLASS = dict(zip(ABC, '001223'))


def span(x, y):
    return [i for i, (a, b) in enumerate(zip(x, y)) if a != b]


def books(n, rules, alphabet=ABC, classes=CLASS):
    words = [''.join(t) for t in product('01', repeat=n)]
    rot = {w: {w[i:]+w[:i] for i in range(n)} for w in words}
    w = {}

    def visit(k):
        if k == len(alphabet):
            yield w.copy()
            return
        a = alphabet[k]
        for v in words:
            if not k and v[0] == '1':
                continue
            if any(v == w[b] or (v in rot[w[b]] and classes[b] != classes[a])
                   for b in w):
                continue
            w[a] = v
            for src, dst in rules:
                if a in src+dst and all(c in w for c in src+dst):
                    p = span(''.join(map(w.get, src)), ''.join(map(w.get, dst)))
                    if p[-1]-p[0]+1 > R:
                        break
            else:
                yield from visit(k+1)
            del w[a]
    yield from visit(0)


def obstruction(w, rules):
    n = len(w['0'])
    allowed = set(rules) | {(y, x) for x, y in rules}
    word = {v: a for a, v in w.items()}
    def enc(s):
        return ''.join(map(w.get, s))

    moves = [(span(enc(x), enc(y)), x, y) for x, y in sorted(allowed)]
    moves.sort(key=lambda t: t[0][0]-t[0][-1])
    # For each required move, try to copy the entire visible context at
    # another position.
    for diff, x, y in moves:
        s = diff[-1]-diff[0]+1
        m = R-s
        # A fixed word on either far side suffices for this test.
        left = w.values() if diff[0] < m else [w['0']]
        right = w.values() if diff[-1]+m >= 2*n else [w['0']]
        for l, r in product(left, right):
            old = w['0']+l+enc(x)+r+w['0']
            i = 2*n+diff[0]-m
            text = old[i:i+s+2*m]
            assert len(text) == s+2*m
            for j in range(n):
                # Split text into words so that its first flip has offset j.
                start = m-j
                candidates = {}
                for k in range((-start)//n, (len(text)-1-start)//n+1):
                    pos = start+k*n
                    a, b = max(0, -pos), min(n, len(text)-pos)
                    vals = [h for h in w if w[h][a:b] == text[pos+a:pos+b]]
                    if not vals:
                        break
                    candidates[k] = vals
                else:
                    if j+s > 2*n:
                        return 'separated'
                    for a, b in product(candidates[0], candidates.get(1, '0')):
                        new = list(w[a]+w[b])
                        for u in diff:
                            pos = j+u-diff[0]
                            new[pos] = '1' if new[pos] == '0' else '0'
                        c = word.get(''.join(new[:n]), '?')
                        d = word.get(''.join(new[n:]), '?')
                        if j+s <= n:
                            if any((z+a, z+c) not in allowed
                                   for z in candidates.get(-1, '0')):
                                return 'single'
                        elif (a+b, c+d) not in allowed:
                            return 'pair'
    return 'survives'


if __name__ == '__main__':
    for exchange in (True, False):
        rules = BASE + [('01', '10')] if exchange else BASE
        totals = [72, 3532 if exchange else 4344, 0, 0]
        for n in range(3, R):
            stats = Counter(obstruction(w, rules) for w in books(n, rules))
            print(exchange, n, sum(stats.values()), dict(stats), flush=True)
            assert sum(stats.values()) == totals[n-3] and not stats["survives"]
