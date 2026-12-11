"""Classification of effective-operator changes (all particle numbers) for a jet relative to default."""
import numpy as np
import sys, os
from rmicro import EX
sys.path.insert(0, EX)
from classify import table, kind   # noqa: E402


def occ(s, L):
    return [j for j in range(L) if (int(s) >> j) & 1]


def mi(d, L):
    d %= L
    return d - L if d > L // 2 else d


def counts(s, L, m):
    c = [0] * m
    for j in occ(s, L):
        c[j % m] += 1
    return tuple(c)


def word(s, L, m):
    w = tuple(j % m for j in occ(s, L))
    return min(w[i:] + w[:i] for i in range(len(w))) if w else ()


def classify_matrix(words, M, L, m, tol=1e-8, maxN=4):
    """Summary of nonzero elements of M: N-changing (by N pair), and N-conserving split into
    diagonal / residue-conserving (all N_a and word kept) / Na_changing / word_exchange; one-body hops listed."""
    nn = np.array([bin(int(s)).count('1') for s in words])
    C = [counts(s, L, m) for s in words]
    Wd = [word(s, L, m) for s in words]
    res = {}
    onebody = {}
    rows, cols = np.nonzero(np.abs(M) > tol)
    for a, b in zip(rows, cols):
        if nn[a] > maxN or nn[b] > maxN:
            continue
        if nn[a] != nn[b]:
            key = f'N{nn[b]}->N{nn[a]}'
        elif a == b:
            key = f'N{nn[a]}_diag'
        elif C[a] != C[b]:
            key = f'N{nn[a]}_Na_changing'
        elif Wd[a] != Wd[b]:
            key = f'N{nn[a]}_word_exchange'
        else:
            key = f'N{nn[a]}_residue_conserving_offdiag'
        res[key] = res.get(key, 0) + 1
        if nn[a] == 1 and nn[b] == 1 and a != b:
            d = mi(occ(words[a], L)[0] - occ(words[b], L)[0], L)
            onebody.setdefault(d, []).append(complex(M[a, b]))
        if nn[a] == 1 and nn[b] == 0:
            onebody.setdefault('source', []).append(complex(M[a, b]))
    ob = {str(k): [float(np.round(np.mean(v).real, 9)), float(np.round(np.mean(v).imag, 9))] for k, v in onebody.items()}
    return res, ob


def two_body(words, M, L, m, tol=1e-8):
    T = table(words, M, L, tol=tol)
    out = {}
    for key, amps in T.items():
        kd = kind(key, m)
        a = np.array(amps)
        out[str(key)] = dict(kind=kd, mean=[float(a.mean().real), float(a.mean().imag)],
                             spread=float(np.abs(a - a.mean()).max()), count=len(a))
    return out
