"""Range-3 word moves |u><v|+h.c. whose translation sum conserves given global diagonal charges.
Exact on rings L=9,10 (all basis states). Charges: N1 = #1, N01 = #(01 pairs), Ne/No = sublattice numbers
(even L), N11 = #(11 pairs), N101, residue numbers N_r mod m."""
import itertools, json
import numpy as np

def ring(L):
    st = np.arange(2 ** L); return st, (st[:, None] >> np.arange(L)) & 1

def charge(bits, name, L):
    b = bits; r = np.roll(b, -1, axis=1); r2 = np.roll(b, -2, axis=1)
    if name == 'N1': return b.sum(1)
    if name == 'N01': return ((1 - b) * r).sum(1)
    if name == 'N11': return (b * r).sum(1)
    if name == 'N101': return (b * (1 - r) * r2).sum(1)
    if name == 'N1_1': return (b * r2).sum(1)
    if name.startswith('Nmod'):  # Nmod{m}_{r}
        m, res = map(int, name[4:].split('_')); return b[:, [i for i in range(L) if i % m == res]].sum(1)
    raise ValueError(name)

def moves(charges, Ls=(12,)):
    words = list(itertools.product((0, 1), repeat=3)); ok = []
    for u, v in itertools.combinations(words, 2):
        good = True
        for L in Ls:
            st, bits = ring(L); Q = [charge(bits, c, L) for c in charges]
            for i in range(L):
                idx = [(i + t) % L for t in range(3)]
                m = np.ones(len(st), bool)
                for t in range(3): m &= bits[:, idx[t]] == v[t]
                src = st[m]; dst = src.copy()
                for t in range(3): dst = (dst & ~(1 << idx[t])) | (u[t] << idx[t])
                if any(np.any(q[src] != q[dst]) for q in Q): good = False; break
            if not good: break
        if good: ok.append(''.join(map(str, u)) + '<->' + ''.join(map(str, v)))
    return ok

sets = [['N1'], ['N1', 'N01'], ['N1', 'N11'], ['N1', 'N1_1'], ['Nmod2_0', 'Nmod2_1'],
        ['Nmod2_0', 'Nmod2_1', 'N01'], ['Nmod2_0', 'Nmod2_1', 'N11'], ['Nmod2_0', 'Nmod2_1', 'N1_1'],
        ['N1', 'N01', 'N11'], ['Nmod3_0', 'Nmod3_1', 'Nmod3_2'], ['Nmod4_0','Nmod4_1','Nmod4_2','Nmod4_3']]
out = {}
for s in sets:
    Ls = (12,) if 'Nmod3_0' not in s else (12,)
    mv = moves(s, Ls); out['+'.join(s)] = mv; print(s, mv)
json.dump(out, open('charges.json', 'w'), indent=1)
