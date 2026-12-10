"""Search over general word layouts: word length l, data positions D (0 in D), fixed bits u, window [start,end)
(fields of other words inside the window are unchecked wildcards).  Alphabet: all 2^m strings, or all
(2^m - 1)-subsets (d = 2^m - 1), or given size via combinations.  Reports minimal r."""
import itertools, sys, time, json
from gated import general_gate
from search import fast_ok

def run(m, d, rmax, lmax):
    As = list(itertools.combinations(range(2**m), d))
    for r in range(2*m+1, rmax+1):
        found = []
        for l in range(m+1, lmax+1):
            for rest in itertools.combinations(range(1, l), m-1):
                D = [0] + list(rest); spread = D[-1] + 1
                if l + spread > r: continue
                for start in range(-(l-1), 1):
                    end = start + r
                    if end < l + spread: continue
                    for u in itertools.product((0, 1), repeat=l-m):
                        for A in As:
                            g = general_gate(l, D, u, start, end, list(A))
                            if fast_ok(g):
                                found.append(dict(r=r, l=l, D=D, u=''.join(map(str, u)), start=start, A=[format(x, '0%db' % m) for x in A]))
        print('r', r, 'found', len(found), flush=True)
        if found: return found
    return []

if __name__ == '__main__':
    m, d, rmax, lmax = map(int, sys.argv[1:5]); t = time.time()
    f = run(m, d, rmax, lmax)
    print('m', m, 'd', d, 'min r', f[0]['r'] if f else None, round(time.time()-t, 1), 's')
    for x in f[:8]: print(json.dumps(x))
