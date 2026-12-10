"""Reviewer's own search for maximal binary cross-bifix-free codes (does not use codes.py).
Vertices: self-bifix-free (unbordered) words of length l.  Edge u~v iff no proper prefix of u equals a proper
suffix of v and vice versa.  Maximum clique by Bron-Kerbosch/Tomita-style branch and bound with greedy colouring,
using int bitsets; symmetry: complement and reversal both preserve the property, so fix nothing, just search.
Usage: python3 -I contrib/qubit_compiler_review_20261210/code_search.py codes_out.json"""
import sys, json, time, itertools

def bordered(u, v):
    """True if some proper nonempty prefix of u equals a proper suffix of v."""
    l = len(u)
    return any(u[:k] == v[l-k:] for k in range(1, l))

def is_cbf(code):
    return all(not bordered(u, v) for u in code for v in code)

def max_clique(n, adj):
    best = [0, 0]                         # size, bitset
    def colour_sort(P):
        # greedy colouring: returns list of (vertex, colour) in increasing colour
        order = []; col = 0; U = P
        while U:
            col += 1; Q = U
            while Q:
                v = (Q & -Q).bit_length()-1; Q &= ~(1 << v); Q &= ~adj[v]
                U &= ~(1 << v); order.append((v, col))
        return order
    def expand(R, rsize, P):
        order = colour_sort(P)
        for v, c in reversed(order):
            if rsize + c <= best[0]: return
            R2 = R | (1 << v); NP = P & adj[v]
            if NP: expand(R2, rsize+1, NP)
            elif rsize+1 > best[0]: best[0] = rsize+1; best[1] = R2
            P &= ~(1 << v)
    expand(0, 0, (1 << n)-1)
    return best[0], [i for i in range(n) if best[1] >> i & 1]

def fib(n):
    a, b = 1, 1
    for _ in range(n-1): a, b = b, a+b
    return a

if __name__ == '__main__':
    out = dict(max_code={}, lemma4={})
    claimed = {2: 1, 3: 1, 4: 1, 5: 2, 6: 3, 7: 5, 8: 8, 9: 14}
    lmax = int(sys.argv[2]) if len(sys.argv) > 2 else 9
    for l in range(2, lmax+1):
        t0 = time.time()
        words = [''.join(w) for w in itertools.product('01', repeat=l)]
        V = [w for w in words if not bordered(w, w)]
        n = len(V); adj = [0]*n
        for i in range(n):
            for j in range(n):
                if i != j and not bordered(V[i], V[j]) and not bordered(V[j], V[i]): adj[i] |= 1 << j
        size, cl = max_clique(n, adj)
        code = [V[i] for i in cl]
        assert is_cbf(code)
        out['max_code'][l] = dict(size=size, claimed=claimed.get(l), match=(size == claimed.get(l)),
                                  n_unbordered=n, example=code, sec=round(time.time()-t0, 2))
        print(l, out['max_code'][l], flush=True)
    for l in range(4, 13):
        code = ['0'+''.join(x)+'011' for x in itertools.product('01', repeat=l-4) if '11' not in ''.join(x)]
        out['lemma4'][l] = dict(size=len(code), F_l_minus_2=fib(l-2), size_ok=len(code) == fib(l-2), cross_bifix_free=is_cbf(code),
                                maximal_size=out['max_code'].get(l, {}).get('size'))
        print('lemma4', l, out['lemma4'][l], flush=True)
    json.dump(out, open(sys.argv[1], 'w'), indent=1)
