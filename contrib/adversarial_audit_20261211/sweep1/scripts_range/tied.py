"""Does the lb_linear verdict change if the parent bond is real symmetric (h(u->v) = h(v->u))?
Then the formal symbols L(x,c,c2)=L(x,c2,c), R(c,z,c2)=R(c2,z,c), 2(a,b,a2,b2)=2(a2,b2,a,b) are tied, and the
'every symbol column' test of lb_linear is replaced by 'every tied-symbol column'. Uses lb_linear's equation generator.
Searches the lb_search candidate space at range r for sets that FAIL lb_linear but PASS the tied version."""
import sys, itertools, json
sys.path.insert(0, '/home/user/cd-conjecture/contrib/qubit_range_shrink_20261211/lowerbound')
import lb_linear
from lb_linear import shapes, equations, solve


def canon(sym):
    if sym[0] == 'L': _, x, c, c2 = sym; return ('L', x, min(c, c2), max(c, c2))
    if sym[0] == 'R': _, c, z, c2 = sym; return ('R', min(c, c2), z, max(c, c2))
    _, a, b, a2, b2 = sym; return ('2',) + min((a, b, a2, b2), (a2, b2, a, b))


def check_tied(W, r):
    S = sorted(shapes(W), key=lambda E: -E[-1])
    if S[0][-1] + 1 > r: return ('span',)
    for E in S:
        def gen():
            for v, rhs, desc in equations(W, r, E):
                acc = {}
                for sy, c in rhs: acc[canon(sy)] = acc.get(canon(sy), 0) + c
                yield v, frozenset((k, c) for k, c in acc.items() if c), desc
        res = solve(gen())
        if res is not None: return ('shape', E, res[0])
    return None


if __name__ == '__main__':
    r = int(sys.argv[1]); d = int(sys.argv[2])
    found = 0
    for l in range(2, r):
        mreg = min(l, r - l)
        for c in itertools.product((0, 1), repeat=l - mreg):
            cand = [tuple(x) + c for x in itertools.product((0, 1), repeat=mreg)]
            for W in itertools.combinations(cand, d):
                W = list(W)
                if W[0][0] == 1: continue
                a = lb_linear.check(W, r)
                if a is None: continue
                if a[0] == 'span': continue
                b = check_tied(W, r)
                if b is None:
                    found += 1
                    print('DIFF', r, [''.join(map(str, w)) for w in W], 'lb_linear:', a[:3], flush=True)
                    if found > 5: sys.exit()
    print('done r=%d d=%d diffs=%d' % (r, d, found))
