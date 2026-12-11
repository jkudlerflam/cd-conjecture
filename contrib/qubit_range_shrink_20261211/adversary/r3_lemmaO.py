"""Adversary round 3: independent test of loophole Lemma O, [G_i(N), P_N(h)] = 0 for all h, G_i = J0^dag T^i J0.
(a) thermometer d=3 code 0001/1001/1101 (l=4; feasible at r=6 by Theorem B) -- must satisfy it.
(b) a code with overlapping alignments that is a genuine exact compiler: the d=2, l=2 code {00, 11}?  No -- we use
    the d=2 code span{|01>, |10>} (l=2): T^1 maps alignment-0 strings (01|10)^N to alignment-1 strings; G_1 = ?
(c) negative control: {00, 01} (l=2, d=2), which cannot be exact (all-zero string lies in both alignments).
(d) the literal compiled chain: G_i commutes with the literal parent ring operator for the d=3 thermometer
    compiled H -- trivially, since we also check that G_i = 0 there.
All with own code (dense, small N)."""
import itertools
import numpy as np

def J0(words, N):
    l = len(words[0]); d = len(words)
    J = np.zeros((2 ** (l * N), d ** N))
    for k, seq in enumerate(itertools.product(range(d), repeat=N)):
        J[int(''.join(words[c] for c in seq), 2), k] = 1
    return J

def Vcode(vecs, N):
    """general (entangled) code: vecs = list of 2^l arrays (orthonormalised)"""
    V = np.array(vecs, dtype=complex).T
    V, _ = np.linalg.qr(V)
    J = V
    for _ in range(N - 1):
        J = np.kron(J, V)
    return J

def shift(nq):
    T = np.zeros((2 ** nq, 2 ** nq))
    for s in range(2 ** nq):
        b = format(s, '0%db' % nq); t = b[-1] + b[:-1]   # cyclic shift by one qubit
        T[int(t, 2), s] = 1
    return T

def ringP(h, d, N):
    P = np.zeros((d ** N, d ** N), complex)
    for k in range(N):
        k2 = (k + 1) % N
        op = np.kron(h, np.eye(d ** (N - 2))).reshape([d] * (2 * N))
        order = [k, k2] + [x for x in range(N) if x not in (k, k2)]
        inv = list(np.argsort(order))
        P += op.transpose(inv + [N + x for x in inv]).reshape(d ** N, d ** N)
    return P

rng = np.random.default_rng(0)
def Gmat(words, N, i):
    """G_i = J0^dag T^i J0 for a codeword code, via string shifts (T = cyclic shift by one qubit)."""
    d = len(words); seqs = list(itertools.product(range(d), repeat=N))
    strs = [''.join(words[c] for c in seq) for seq in seqs]; pos = {s: k for k, s in enumerate(strs)}
    G = np.zeros((d ** N, d ** N))
    for k, s in enumerate(strs):
        t = s[-i:] + s[:-i]
        if t in pos:
            G[pos[t], k] = 1
    return G

def test(name, words, d, l, N):
    out = []
    for i in range(1, l):
        G = Gmat(words, N, i)
        worst = 0.0
        for _ in range(3):
            A = rng.normal(size=(d * d, d * d)) + 1j * rng.normal(size=(d * d, d * d)); h = A + A.conj().T
            P = ringP(h, d, N)
            c = np.linalg.norm(G @ P - P @ G) / max(np.linalg.norm(G) * np.linalg.norm(P), 1e-300)
            worst = max(worst, c)
        out.append((i, round(float(np.linalg.norm(G)), 6), float(worst)))
    print(name, 'N=%d' % N, [(i, '||G||=%g' % g, 'rel comm=%.2e' % c) for i, g, c in out], flush=True)

for N in (3, 4, 5):
    test('thermometer d3 l4', ['0001', '1001', '1101'], 3, 4, N)
for N in (3, 4, 5):
    test('codeword {00,01} (neg control)', ['00', '01'], 2, 2, N)
    test('codeword {01,10} (neg control)', ['01', '10'], 2, 2, N)
