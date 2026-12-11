"""Word labels with letter-conserving NN dynamics: is whole-word exchange ever the CLOSEST label-changing process?
Labels = a code C of length-s words over r letters.  Adjacent words a|b (no gap; a gap only adds hops) change only by
adjacent letter transpositions, so the minimal perturbative order of ab -> a'b' is >= the Kendall-tau (adjacent
transposition) distance d_K(ab, a'b') between the 2s-letter strings.  Exchange is the leading label process for the
pair {a,b} iff d_K(ab, ba) < d_K(ab, a'b') for every other C-pair (a',b') not in {(a,b),(b,a)} with the same content.
We search, for small s and r, the largest code in which this holds for ALL ordered pairs a != b
('exchange-dominant codes').  usage: python word_codes.py"""
import itertools, sys
from functools import lru_cache


def dK(x, y):
    # adjacent-transposition distance between strings with equal multiset: greedy matching of equal letters in order
    pos = {}
    for i, ch in enumerate(y):
        pos.setdefault(ch, []).append(i)
    cnt = {}
    perm = []
    for ch in x:
        k = cnt.get(ch, 0); perm.append(pos[ch][k]); cnt[ch] = k + 1
    inv = 0
    for i in range(len(perm)):
        for j in range(i + 1, len(perm)):
            inv += perm[i] > perm[j]
    return inv


def ok_pair(a, b, C):
    ab = a + b; d0 = dK(ab, b + a); cont = sorted(ab)
    for a2 in C:
        for b2 in C:
            if (a2, b2) in ((a, b), (b, a)):
                continue
            s2 = a2 + b2
            if sorted(s2) != cont:
                continue
            if dK(ab, s2) <= d0:
                return False
    return True


def code_ok(C):
    return all(ok_pair(a, b, C) for a in C for b in C if a != b)


def max_code(words):
    best = []
    # backtracking with pruning: add words in order, check new pairs and that old pairs stay ok
    def rec(i, C):
        nonlocal best
        if len(C) > len(best):
            best = list(C)
        if len(C) + (len(words) - i) <= len(best):
            return
        for j in range(i, len(words)):
            C2 = C + [words[j]]
            if code_ok(C2):
                rec(j + 1, C2)
    rec(0, [])
    return best


if __name__ == '__main__':
    for r, smax in [(2, 5), (3, 3)]:
        for s in range(1, smax + 1):
            words = [''.join(w) for w in itertools.product('abc'[:r], repeat=s)]
            C = max_code(words)
            print(f'r={r} s={s}: largest exchange-dominant code size {len(C)}: {C}', flush=True)
