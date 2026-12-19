"""Reachable physical words from two A's and the new upper cancellations."""
from itertools import product

from rods import BAD, HIGH, cut, put, regular


def legal(w):
    return (all(p not in w for p in BAD | HIGH)
            and "AAAAA" not in w)


def walk(n, x, y):
    d = n+2
    initial = "AAAA1"+y+"1A11A1"+x+"1AAAA"
    # Leave the two outer runs intact. Each legal A hop flips the crossed bit.
    pending = [initial]
    reached = set()
    edges = set()
    loc = {}
    while pending:
        w = pending.pop()
        if w in reached:
            continue
        reached.add(w)
        vs = w[4:-4]
        i, j = [k for k, v in enumerate(vs) if v == "A"]
        loc[w] = i-d, j-1-d
        assert legal(w)
        for k in range(4, len(w)-5):
            if w[k:k+2] not in ("A0", "A1", "0A", "1A"):
                continue
            t = w[k:k+2][::-1].translate(str.maketrans("01", "10"))
            z = w[:k]+t+w[k+2:]
            if not legal(z):
                continue
            if 'AA' in z[4:-4]:
                # Adjacent mobile A's would have to make a legal dimer.
                # The hop leaves a 0 or came from forbidden A0A.
                raise AssertionError((w, z))
            pending.append(z)
            edges.add((w, z))
    assert loc[initial] == (0, 2)
    truth = set()
    bits = "1"+y+"1111"+x+"1"
    for p in range(-d+1, d+2):
        for q in range(p+1, d+2):
            if q > p+1 or (p in (0, 1)) == (bits[p+d] == "1"):
                truth.add((p, q))
    assert len(reached) == len(truth) and set(loc.values()) == truth
    assert {(loc[v], loc[w]) for v, w in edges} == {
        ((p, q), a) for p, q in truth
        for a in [(p+1, q), (p-1, q), (p, q+1), (p, q-1)] if a in truth}
    return len(truth)


def corrections(L):
    # The fast correction to an 11 at the right of a four-run on zero layouts.
    count = 0
    for w in regular(L):
        if "B" in w or any(cut(w, j, 3) in BAD for j in range(L)):
            continue
        for j in range(L):
            if cut(w, j, 7) != "1AAAA11" or cut(w, j+7, 1) not in "01":
                continue
            z = put(w, j+5, "A0")
            outputs = []
            for i in range(L):
                tgt = {"0A": "BB", "A0": "BA"}.get(cut(z, i, 2))
                if not tgt:
                    continue
                out = put(z, i, tgt)
                if cut(out, (i-1)%L, 2) in HIGH or cut(out, (i+1)%L, 2) in HIGH:
                    outputs.append((i, out))
            assert outputs == [((j+5)%L, put(w, j+5, "BA"))]
            count += 1
    return count


if __name__ == "__main__":
    for n in range(1, 5):
        words = ["".join(x) for x in product("01", repeat=n)]
        number = sum(walk(n, x, y) for x in words for y in words)
        print("n", n, "tape pairs", len(words)**2, "physical vertices", number)
    for L in range(8, 11):
        print("L", L, "fast corrections", corrections(L))
