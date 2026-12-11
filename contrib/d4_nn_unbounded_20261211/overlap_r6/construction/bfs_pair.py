"""bfs_pair.py — are two words in the same Krylov component (OBC or PBC)?  Bidirectional BFS on the move graph of
a structure rep[16] (generic amplitudes per class).  Usage: python bfs_pair.py '<rep json>' w1 w2 [pbc] [cap]"""
import sys, json
from verify4 import moves_of


def neighbors(s, nb, L, pbc):
    bonds = [(i, i + 1) for i in range(L - 1)] + ([(L - 1, 0)] if pbc else [])
    for i, j in bonds:
        for q in nb[4 * s[i] + s[j]]:
            t = list(s); t[i], t[j] = q // 4, q % 4
            yield tuple(t)


def same_component(rep, w1, w2, pbc=False, cap=4_000_000):
    nb = moves_of(rep); L = len(w1)
    a = tuple(int(c) for c in w1); b = tuple(int(c) for c in w2)
    A, B = {a}, {b}; fa, fb = [a], [b]
    while fa and fb:
        if len(A) > len(B):
            A, B, fa, fb = B, A, fb, fa
        nf = []
        for s in fa:
            for t in neighbors(s, nb, L, pbc):
                if t in B:
                    return True, len(A) + len(B)
                if t not in A:
                    A.add(t); nf.append(t)
        fa = nf
        if len(A) + len(B) > cap:
            return None, len(A) + len(B)
    return False, len(A) + len(B)


if __name__ == '__main__':
    rep = json.loads(sys.argv[1]); pbc = len(sys.argv) > 4 and sys.argv[4] == 'pbc'
    cap = int(sys.argv[5]) if len(sys.argv) > 5 else 4_000_000
    print(sys.argv[2], sys.argv[3], 'pbc' if pbc else 'obc', same_component(rep, sys.argv[2], sys.argv[3], pbc, cap))
