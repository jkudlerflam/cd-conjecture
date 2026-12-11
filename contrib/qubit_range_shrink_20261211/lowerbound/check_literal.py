"""Literal check of the SYNC constructions (class C_inv, no gap claimed).

Builds the range-r operator Q of the construction, applies H_L = sum_i T^i Q T^-i literally to every legal basis
state of the ring of N words (L = l*N qubits, all L windows, wrap-around included) and checks
  (a) every output string is legal at alignment 0  (invariance of V_0),
  (b) the matrix of H_L on V_0 equals the parent ring Hamiltonian P_N(h) built independently with numpy (kron),
  (c) Q is Hermitian,
for random complex Hermitian bonds h.
Usage: python3 check_literal.py  (runs the designs in DESIGNS)
"""
import itertools, json, sys
import numpy as np

DESIGNS = [  # (d, r, offset o, words)
    (3, 6, 0, ['0001', '1001', '1101']),
    (4, 7, 0, ['00001', '01001', '10001', '11001']),
    (5, 8, 0, ['00001', '00101', '01101', '10001', '11001']),
    (6, 8, 0, ['00001', '00101', '01101', '10001', '11001', '11101']),
    (7, 9, 0, ['000001', '010001', '011001', '100001', '101001', '110001', '111001']),
    (8, 10, 0, ['0000001', '0010001', '0100001', '0110001', '1000001', '1010001', '1100001', '1110001']),
]


def build_Q(W, r, o, h):
    d = len(W); l = len(W[0])
    nb = r - o - l  # bits of word k+1 inside the window
    Q = {}
    nprev = (o + l - 1) // l  # words before word k needed to fill o bits
    for seq in itertools.product(range(d), repeat=nprev + 2):
        s = ''.join(W[a] for a in seq)
        start = nprev * l - o
        y = s[start:start + r]
        if len(y) < r:
            raise ValueError
        a, b = seq[nprev], seq[nprev + 1]
        out = {}
        for a2 in range(d):
            for b2 in range(d):
                y2 = y[:o] + W[a2] + W[b2][:nb] + y[o + l + nb:]
                assert W[b2][nb:] == W[b][nb:]
                out[y2] = out.get(y2, 0) + h[a2 * d + b2, a * d + b]
        if y in Q:
            assert Q[y] == out
        Q[y] = out
    return Q


def parent(h, d, N):
    I = np.eye(d)
    P = np.zeros((d ** N, d ** N), complex)
    for k in range(N):
        if k < N - 1:
            ops = [I] * k + [h] + [I] * (N - k - 2)
            M = ops[0]
            for op in ops[1:]:
                M = np.kron(M, op)
        else:  # bond (N-1, 0)
            hh = h.reshape(d, d, d, d)
            # permute: act on sites N-1 and 0
            M = np.zeros((d ** N, d ** N), complex)
            for idx in itertools.product(range(d), repeat=N):
                for a2 in range(d):
                    for b2 in range(d):
                        jdx = (b2,) + idx[1:N - 1] + (a2,)
                        c = hh[a2, b2, idx[N - 1], idx[0]]
                        if c != 0:
                            M[np.ravel_multi_index(jdx, (d,) * N), np.ravel_multi_index(idx, (d,) * N)] += c
        P += M
    return P


def run(d, r, o, W, N, seed):
    rng = np.random.default_rng(seed)
    A = rng.normal(size=(d * d, d * d)) + 1j * rng.normal(size=(d * d, d * d))
    h = A + A.conj().T
    Q = build_Q(W, r, o, h)
    herm = all(abs(Q.get(y2, {}).get(y, 0) - np.conj(c)) < 1e-12 for y, out in Q.items() for y2, c in out.items())
    l = len(W[0]); L = l * N
    widx = {w: i for i, w in enumerate(W)}
    states = list(itertools.product(range(d), repeat=N))
    index = {s: i for i, s in enumerate(states)}
    Hm = np.zeros((len(states), len(states)), complex)
    leak = 0
    for s in states:
        sig = ''.join(W[a] for a in s)
        res = {}
        for i in range(L):
            y = ''.join(sig[(i + q) % L] for q in range(r))
            if y in Q:
                for y2, c in Q[y].items():
                    lst = list(sig)
                    for q in range(r):
                        lst[(i + q) % L] = y2[q]
                    t = ''.join(lst)
                    res[t] = res.get(t, 0) + c
        for t, c in res.items():
            if abs(c) < 1e-14:
                continue
            words = [t[k * l:(k + 1) * l] for k in range(N)]
            if all(w in widx for w in words):
                Hm[index[tuple(widx[w] for w in words)], index[s]] += c
            else:
                leak += 1
    P = parent(h, d, N)
    return dict(d=d, r=r, l=l, N=N, L=L, hermitian_Q=bool(herm), leaks=leak,
                max_dev=float(np.abs(Hm - P).max()), normP=float(np.abs(P).max()))


if __name__ == '__main__':
    out = []
    for d, r, o, W in DESIGNS:
        for N in (2, 3, 4) if d <= 6 else (2, 3):
            rec = run(d, r, o, W, N, seed=d * 10 + N)
            print(json.dumps(rec), flush=True)
            out.append(rec)
    json.dump(out, open('check_literal.json', 'w'), indent=1)
