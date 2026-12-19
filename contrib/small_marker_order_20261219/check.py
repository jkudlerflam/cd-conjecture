"""Check the spacing split and finite-walk rotations on physical configurations."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import importlib.util

import numpy as np

ETA = F(1, 64)
ROOT = Path(__file__).resolve().parents[1]


def physical_model(d):
    path = ROOT / f'd{d}_range3_20261219' / 'model.py'
    spec = importlib.util.spec_from_file_location(f'physical_{d}', path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def scalar(d, a, b):
    """Unequal endpoint inverse by exact elimination."""
    states = list(product(range(a+1), range(b+1)))
    h = []
    for i, j in states:
        row = [F(-int(abs(i-k)+abs(j-l) == 1)) for k, l in states]
        extra = (ETA*(int(i == 0)-int(j == b)) if d == 4
                 else F(int(i == a)+int(j == b)))
        row[states.index((i, j))] = 8+extra
        row.append(F(int((i, j) == (a, 0))))
        h.append(row)
    for k in range(len(h)):
        pivot = h[k][k]
        assert pivot > 0
        h[k] = [v/pivot for v in h[k]]
        for i in range(len(h)):
            if i != k and h[i][k]:
                h[i] = [x-h[i][k]*y for x, y in zip(h[i], h[k])]
    return h[states.index((a, 0))][-1]


def split(d):
    m, s = (6, F(17, 4)) if d == 4 else (4, F(2))
    rng = range(6)
    f = {(a, b): scalar(d, a, b) for a, b in product(rng, repeat=2)}
    u = [F(0)]
    for j in range(5):
        u.append(u[-1]+f[j+1, j]-f[j, j])
    for n in (2, 4):
        lo, x, hi = (f[k, k] for k in (n-1, n, n+1))
        slope = s*(hi-lo)/2
        sigma = s*(2*x-hi-lo)/2
        price = s*x-(n+m)*slope
        assert slope > sigma > 0
        for a, b in product(rng, repeat=2):
            assert f[a, b]-f[b, b] <= u[a]-u[b]
            v = price+slope*(m+b)-s*f[a, b]+s*(u[a]-u[b])
            assert v >= sigma*abs(b-n)
            if b == a == n:
                assert v == 0
        print('dimension', d, 'target', n, 'local slack', float(sigma))
    return f


def active(d, a, b):
    """Coordinate frame for the two neighbouring tapes around one chosen marker."""
    tags = ('00', '01', '10', '11') if d == 4 else ('0', '1')
    def put(w, k, c):
        return w[:k]+c+w[k:]

    src, out = [], []
    for bits in product('01', repeat=a+b):
        l, r = ''.join(bits[:a]), ''.join(bits[a:])
        src.append('AABB1'+r+'0AABB1'+l+'0' if d == 4
                   else 'WA0'+r+'AWA0'+l+'A')
        for i, j, x, y, t in product(range(a+1), range(b+1), 'AB', 'AB', tags):
            left, right = put(l, i, x), put(r, j, y)
            if d == 4:
                out.append(t[0]+'BA'+t[1]+right+'0AABB1'+left)
            else:
                out.append('W'+t+right+'AWA0'+left)
    assert len(set(out)) == len(out)
    return src, {x: i for i, x in enumerate(out)}


def matrices(mod, d, a, b):
    src, idx = active(d, a, b)
    y = np.zeros((len(idx), len(src)), complex)
    k = np.zeros((len(idx), len(idx)), complex)
    mix = np.zeros_like(k)

    def tag(word):
        return mod.paths(word)[0][0]

    for j, word in enumerate(src):
        if d == 4:
            for (kind, dst), z in mod.high(word).items():
                if kind == 2 and dst in idx:
                    y[idx[dst], j] += z
        else:
            for (kind, mid), z in mod.paths(word)[1].items():
                if kind == 'relay':
                    for (rule, dst), v in mod.paths(mid)[1].items():
                        if rule == 'relay' and dst in idx:
                            y[idx[dst], j] -= z*v/tag(mid)
    for word, j in idx.items():
        if d == 4:
            _, _, count, e = mod.counts(word)
            contact = mod.high(word, ('contact',))[0, word]
            k[j, j] = e+float(ETA)*(3*count+2*contact)
            terms = mod.paths(word, ('walk', 'mix'))
        else:
            (_, e, _), terms = mod.paths(word)
            k[j, j] = e
        for (kind, dst), v in terms.items():
            if kind not in ('walk', 'mix'):
                continue
            if dst not in idx:
                assert mod.counts(dst)[1] if d == 4 else tag(dst)
            else:
                (k if kind == 'walk' else mix)[idx[dst], j] += v
    for h in (k, mix):
        assert np.array_equal(h, h.conj().T)
    return k, mix, y


def norm(h):
    return max(abs(h).sum(i).max() for i in (0, 1))


def rotation(d, f):
    mod = physical_model(d)
    s = 17/4 if d == 4 else 2
    qmax = err = 0
    count = 0
    for a, b in product(range(3), repeat=2):
        if a+b > 2:
            continue
        h, mix, y = matrices(mod, d, a, b)
        base = np.linalg.solve(h, y)
        assert norm(y.T@base-s*float(f[a, b])*np.eye(y.shape[1])) < 2e-13
        assert norm(base.conj().T@mix@base) < 2e-13
        k = h+mix/12
        walk = np.eye(len(k))-k/12
        qmax = max(qmax, norm(walk))
        assert qmax <= .8
        term = y.copy()
        gen = np.zeros_like(y)
        exact = np.linalg.solve(k, y)
        for r in range(20):
            gen += term/12
            term = walk@term
            assert norm(y-k@gen-term) < 2e-13
            assert norm(term) <= .8**(r+1)*norm(y)+2e-13
            rot = gen.conj().T@k@gen-gen.conj().T@y-y.T@gen
            assert norm(rot+y.T@(gen+np.linalg.solve(k, term))) <= (
                norm(gen-exact)**2*norm(k)+2e-13)
            err = max(err, norm(rot+y.T@gen+gen.conj().T@term))
            count += 1
    assert err < 2e-13
    print('dimension', d, 'rotation checks', count, 'max norm', qmax,
          'identity error', f'{err:.2e}')


if __name__ == '__main__':
    for dimension in (4, 5):
        rotation(dimension, split(dimension))
