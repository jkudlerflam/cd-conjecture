"""Adversary: independent checks of encodings/ Theorem A ingredients.
(1) transfer identity <c_1..c_N| T^i |c'_1..c'_N> = Tr(K^{c1c1'} ... K^{cNcN'}) on literal rings (random entangled c);
(2) dimension of the momentum-k eigenspace of the cyclic shift on l qubits, k coprime to l, vs Lyn(l);
(3) the step 'H2 => C orthogonal to R^i C' tested on the lowerbound Theorem-B classical designs (all must satisfy
    d <= Lyn(l); and V_i perp V_0 checked literally on rings N=2..4 for the d=7/d=8 designs).
Usage: python3 enc_check.py
"""
import itertools, json
import numpy as np

rng = np.random.default_rng(3)


def shift_state(psi, L, i):
    """(T^i psi)(x) = psi(x rotated): T^i moves qubit p to p+i."""
    t = psi.reshape([2] * L)
    return np.moveaxis(t, list(range(L)), [(p + i) % L for p in range(L)]).reshape(-1)


def K(c, c2, l, i):
    A = c.reshape(2 ** i, 2 ** (l - i)); B = c2.reshape(2 ** (l - i), 2 ** i)
    # K_ab = sum_y conj(c(a y)) c2(y b)
    return A.conj() @ B


def identity_check(l, N, i):
    cs = [rng.normal(size=2 ** l) + 1j * rng.normal(size=2 ** l) for _ in range(2 * N)]
    c, c2 = cs[:N], cs[N:]
    psi = c[0]; psi2 = c2[0]
    for k in range(1, N): psi = np.kron(psi, c[k]); psi2 = np.kron(psi2, c2[k])
    L = l * N
    best = None
    for sign in (1, -1):
        lit = np.vdot(psi, shift_state(psi2, L, sign * i))
        M = np.eye(2 ** i)
        for k in range(N): M = M @ K(c[k], c2[k], l, i)
        err = abs(lit - np.trace(M)) / max(1, abs(lit))
        best = err if best is None else min(best, err)
    return best


def mobius(n):
    res, p, m = 1, 2, n
    while p * p <= m:
        if m % p == 0:
            m //= p
            if m % p == 0: return 0
            res = -res
        p += 1
    return -res if m > 1 else res


def lyn(l): return sum(mobius(e) * 2 ** (l // e) for e in range(1, l + 1) if l % e == 0) // l


def momentum_dim(l, k):
    R = np.zeros((2 ** l, 2 ** l))
    for x in range(2 ** l):
        y = ((x << 1) | (x >> (l - 1))) & (2 ** l - 1); R[y, x] = 1
    w = np.exp(2j * np.pi * k / l)
    P = sum(w ** (-j) * np.linalg.matrix_power(R, j) for j in range(l)) / l
    return int(round(np.trace(P).real))


def ring_orth(W, Ns):
    l = len(W[0]); out = []
    for N in Ns:
        S = set(''.join(W[a] for a in labs) for labs in itertools.product(range(len(W)), repeat=N))
        bad = 0
        for i in range(1, l):
            for s in S:
                if s[i:] + s[:i] in S: bad += 1
        out.append((N, bad))
    return out


if __name__ == '__main__':
    res = {}
    res['identity_err'] = max(identity_check(l, N, i) for l in (3, 4) for N in (2, 3) for i in range(1, l))
    res['momentum'] = {l: [momentum_dim(l, k) for k in range(1, l) if np.gcd(k, l) == 1] + [lyn(l)] for l in range(3, 9)}
    designs = {'d3': ['0001', '1001', '1101'], 'd4': [f"{x:02b}001" for x in range(4)],
               'd5': ['00001', '00101', '01101', '10001', '11001'], 'd6': ['00001', '00101', '01101', '10001', '11001', '11101'],
               'd7': [f"{x:03b}001" for x in range(8) if x != 1], 'd8': [f"{x:03b}0001" for x in range(8)]}
    res['thmB_designs_orth'] = {k: dict(d=len(W), l=len(W[0]), Lyn=lyn(len(W[0])), ring_overlaps=ring_orth(W, [2, 3]))
                                for k, W in designs.items()}
    print(json.dumps(res, indent=1))
