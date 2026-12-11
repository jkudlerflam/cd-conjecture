"""Common helpers for the codeword-compiler lower bound (lowerbound/ workstream).

Words: tuples of bits of length l. Legal (bi-infinite) strings: concatenations of words at alignment 0,
word k on positions [k*l, (k+1)*l).
"""
import itertools


def concat(seq, W):
    out = []
    for a in seq:
        out.extend(W[a])
    return tuple(out)


def diffset(u, v):
    return tuple(i for i in range(len(u)) if u[i] != v[i])


def spread(W):
    l = len(W[0])
    D = [i for i in range(l) if len({w[i] for w in W}) > 1]
    return (max(D) - min(D) + 1) if D else 0, D


def normalize(W):
    """Rotate a constant prefix to the end (same legal strings up to shift, same block isometry)."""
    l = len(W[0])
    _, D = spread(W)
    j = min(D)
    return [tuple(w[j:] + w[:j]) for w in W]
