"""Exact tests of the extra visits and the two terminal read directions."""
from collections import Counter, defaultdict
from itertools import combinations, product

from check import lengths, valid

# Each value gives the replacement, sign and number of factors 1/sqrt(2).
# W is measured in units sqrt(m).
BULK = {"B0": [("1A", -1, 0), ("A0", 1, 1)],
        "B1": [("0A", 1, 0), ("A1", -1, 1)]}
for pair, choices in list(BULK.items()):
    for other, sign, power in choices:
        BULK.setdefault(other, []).append((pair, sign, power))


def moves(word):
    for i in range(len(word)):
        row = word[i:] + word[:i]
        for other, sign, power in BULK.get(row[:2], []):
            y = other + row[2:]
            y = y[-i:] + y[:-i]
            if valid(y):
                yield y, sign, power


def returns(word):
    ans = Counter()
    for y, s, p in moves(word):
        assert sorted(lengths(y)) == [1]+sorted(lengths(word))
        for z, t, q in moves(y):
            if set(lengths(z)) <= {3, 5}:
                ans[z, p+q] += s*t
    return ans


def expected(word):
    # Compute W F^+ W on a single leg in the basis with the heads unmoved.
    ans = Counter()
    n = len(word)
    k = word.index("B")
    ans[word, 2] = 1
    y = (k+1) % n
    if word[(k+2) % n] != "A":
        ans[word, 0] = 1
        z = list(word)
        z[k], z[y] = str(1-int(word[y])), "B"
        ans["".join(z), 1] = (-1)**(1+int(word[y])+int(word[(k+2) % n]))
    if word[k-2] != "A":
        z = list(word)
        z[k-1], z[k] = "B", str(1-int(word[k-1]))
        ans["".join(z), 1] = (-1)**(int(word[k-1])+int(word[y]))
    return ans


def virtual(n):
    one = two = 0
    for bits in product("01", repeat=n):
        tape = "".join(bits)
        for j in range(n+1):
            word = "AAA1"+tape[:j]+"B"+tape[j:]+"1AAAAA11"
            assert valid(word)
            assert returns(word) == expected(word), word
            one += 1
        for i, j in combinations(range(n+1), 2):
            run = tape[:i]+"B"+tape[i:j]+"B"+tape[j:]
            word = "AAA1"+run+"1"
            assert valid(word)
            # Restore virtual rows labelled by the cuts and changed head.
            # Deleting invalid rows must preserve both preimages of every
            # retained row, even at a zero between two heads.
            for k in (4+i, 5+j):
                for moving in (False, True):
                    if moving and (k == 5+n or word[k+2] == "B"):
                        continue
                    z = list(word)
                    if moving:
                        z[k:k+2] = [str(1-int(word[k+1])), "A"]
                    else:
                        z[k] = "A"
                    z = "".join(z)
                    if not valid(z):
                        continue
                    found = [t for t, _, _ in moves(z) if lengths(t) == [3]]
                    assert word in found
                    left = k+int(moving)-1
                    assert len(found) == 1+(left > 3 and z[left-1] != "B")
            two += 1
    return one, two


def step(vec, k, n, adjoint):
    # Site 0 is the least significant bit. Use sqrt(2)*U or its adjoint.
    out = defaultdict(int)
    for word, value in vec.items():
        bit = (word >> k) & 1
        after = ((word >> (k+1)) & 1) if k+1 < n else 1
        out[word] += value
        out[word ^ (1 << k)] += value*(-1)**(1+bit+after+adjoint)
    return {key: val for key, val in out.items() if val}


def axes(n):
    for k in range(n):
        for word in range(1 << n):
            for left in (False, True):
                path = range(n-1, k-1, -1) if left else range(k)
                v = {word: 1}
                for i in path:
                    v = step(v, i, n, left)
                v = {a ^ (1 << k): b for a, b in v.items()}
                for i in reversed(path):
                    v = step(v, i, n, not left)
                # beta = (-X) on earlier bits, Y on the selected bit.
                y = word ^ ((1 << (k+1))-1)
                amp = (-1)**(k+((word >> k) & 1))   # beta / i
                if left:
                    y ^= (1 << n)-1
                    amp *= (-1)**n                  # -i P beta
                else:
                    amp *= -(-1)**(y & 1)          # i Z_1 beta
                assert v == {y: amp*(1 << len(path))}, (n, k, left, word)
    return 2*n*(1 << n)


if __name__ == "__main__":
    print("length single-leg two-head read-columns")
    for size in range(9):
        print(size, *virtual(size), axes(size))
