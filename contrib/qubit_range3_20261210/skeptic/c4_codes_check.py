"""Independent check of PROOF.md code-length table (max binary cross-bifix-free codes) and Lemma 4 sizes."""
import itertools, sys
def ok_pair(u, v, l):
    return all(u[:m] != v[l - m:] for m in range(1, l))
def maxclique(l):
    words = [''.join(w) for w in itertools.product('01', repeat=l)]
    words = [w for w in words if ok_pair(w, w, l)]
    adj = {w: set(v for v in words if v != w and ok_pair(w, v, l) and ok_pair(v, w, l)) for w in words}
    best = []
    def rec(R, P):
        nonlocal best
        if len(R) > len(best): best = R[:]
        if len(R) + len(P) <= len(best): return
        # simple coloring-free bound
        for v in sorted(P, key=lambda x: -len(adj[x] & P)):
            if len(R) + len(P) <= len(best): return
            rec(R + [v], P & adj[v]); P = P - {v}
    rec([], set(words))
    return best
F = [0, 1, 1]
for i in range(20): F.append(F[-1] + F[-2])
for l in range(2, int(sys.argv[1]) + 1 if len(sys.argv) > 1 else 9):
    b = maxclique(l)
    lem4 = [ '0' + ''.join(x) + '011' for x in itertools.product('01', repeat=l - 4) if '11' not in ''.join(x)] if l >= 4 else []
    assert all(ok_pair(u, v, l) for u in lem4 for v in lem4)
    print(f"l={l}: max cross-bifix-free code size {len(b)} e.g. {b}; Lemma4 size {len(lem4)} = F_(l-2) {F[l-2] if l>=4 else '-'}", flush=True)
