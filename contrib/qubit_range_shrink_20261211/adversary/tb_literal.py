"""Adversary: independent literal check of lowerbound/ Theorem B (ungapped C_inv compilers).
Q built from the README formula: for aligned-window content y in G (word a whole + data part of word b),
Q|y> = sum_{a',b'} <a'b'|h|ab> |y[a->a', b->b']>.  H_L = sum_i T^i Q T^-i on a ring of L = l N qubits.
Check H_L J = J P_N(h) on every legal basis state (leakage and deviation), for random complex Hermitian h.
Usage: python3 tb_literal.py
"""
import itertools, json
import numpy as np


def design(name):
    if name == 'd7':
        return [f"{x:03b}001" for x in range(8) if x != 1], 9, 3
    if name == 'd8':
        return [f"{x:03b}0001" for x in range(8)], 10, 3
    if name == 'd3':
        return ['0001', '1001', '1101'], 6, 2
    if name == 'd4':
        return [f"{x:02b}001" for x in range(4)], 7, 2
    if name == 'd5':
        return ['00001', '00101', '01101', '10001', '11001'], 8, 3
    if name == 'd6':
        return ['00001', '00101', '01101', '10001', '11001', '11101'], 8, 3


def run(name, Ns, seed=0):
    W, r, m = design(name); d = len(W); l = len(W[0])
    rng = np.random.default_rng(seed)
    X = rng.normal(size=(d * d, d * d)) + 1j * rng.normal(size=(d * d, d * d)); h = X + X.conj().T
    idx = {w: i for i, w in enumerate(W)}
    # Q as dict: content y -> list of (y', amp); G = aligned contents
    Q = {}
    for a in range(d):
        for b in range(d):
            y = W[a] + W[b][:r - l]
            Q.setdefault(y, {})
            for a2 in range(d):
                for b2 in range(d):
                    y2 = W[a2] + W[b2][:r - l]
                    Q[y].setdefault(y2, 0)
                    Q[y][y2] += h[a2 * d + b2, a * d + b]
    # sanity: the map y -> (a,b) well defined (G contents determine a,b)
    herm = all(abs(Q[y][y2] - np.conj(Q[y2][y])) < 1e-12 for y in Q for y2 in Q[y])
    out = []
    for N in Ns:
        L = l * N
        leak = 0; dev = 0.0
        for labs in itertools.product(range(d), repeat=N):
            s = ''.join(W[a] for a in labs)
            res = {}
            for i in range(L):
                y = ''.join(s[(i + k) % L] for k in range(r))
                if y in Q:
                    for y2, amp in Q[y].items():
                        t = list(s)
                        for k in range(r): t[(i + k) % L] = y2[k]
                        t = ''.join(t)
                        res[t] = res.get(t, 0) + amp
            # expected J P_N |labs>
            exp = {}
            for k in range(N):
                a, b = labs[k], labs[(k + 1) % N]
                for a2 in range(d):
                    for b2 in range(d):
                        lab2 = list(labs)
                        if N == 1:
                            continue
                        lab2[k] = a2; lab2[(k + 1) % N] = b2
                        t = ''.join(W[x] for x in lab2)
                        exp[t] = exp.get(t, 0) + h[a2 * d + b2, a * d + b]
            if N == 1:   # bond of a word with itself
                a = labs[0]
                for a2 in range(d):
                    pass
            keys = set(res) | set(exp)
            for t in keys:
                v = res.get(t, 0) - exp.get(t, 0)
                if abs(v) > 1e-9:
                    blocks = [t[j * l:(j + 1) * l] for j in range(N)]
                    if all(bk in idx for bk in blocks): dev = max(dev, abs(v))
                    else: leak += 1
        out.append(dict(design=name, d=d, r=r, l=l, N=N, L=L, hermQ=herm, leaks=leak, maxdev=dev))
        print(json.dumps(out[-1]), flush=True)
    return out


if __name__ == '__main__':
    allr = []
    for name, Ns in [('d3', [2, 3, 4, 5]), ('d4', [2, 3, 4]), ('d5', [2, 3]), ('d6', [2, 3]), ('d7', [2, 3, 4]), ('d8', [2, 3, 4])]:
        allr += run(name, Ns)
    json.dump(allr, open('contrib/qubit_range_shrink_20261211/adversary/tb_literal.json', 'w'), indent=1)
