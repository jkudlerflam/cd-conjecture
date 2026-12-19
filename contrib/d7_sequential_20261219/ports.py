"""Compare physical projected bond moves with labeled cuts, on every short gap."""

from collections import Counter
from itertools import product


def render(bits, left, right):
    k = len(bits)
    i, a = left if left else (0, "F")
    j, b = right if right else (k, "F")
    return bits[:i] + a + bits[i:j] + b + bits[j:]


def physical(word, m, n):
    # Exterior memory sites are fixed here. All states have exactly two nonbits.
    out = Counter()
    for j in (0, len(word) - 1):
        a = word[j]
        r = m if j == 0 else n
        if a == r or a == "F":
            y = word[:j] + (r if a == "F" else "F") + word[j + 1:]
            out["release", y] += 1
    out["cost", word] += int(word[0] in "AB")
    for j in range(len(word) - 1):
        p = word[j:j + 2]

        def add(y, tag, amp):
            out[tag, word[:j] + y + word[j + 2:]] += amp

        for bit in "01":
            flip = str(1 - int(bit))
            z = (-1)**int(bit)
            for u, v, tag, amp in (
                    ("A" + bit, bit + "A", "hop", -z),
                    ("B" + bit, bit + "B", "hop", -1),
                    ("A" + bit, flip + "B", "read", 1),
                    ("B" + bit, flip + "A", "read", -z)):
                if p == u:
                    add(v, tag, amp)
                if p == v:
                    add(u, tag, amp)
        if p in ("FA", "FB"):
            add("FB" if p == "FA" else "FA", "turn", 1)
            add(p, "cost", 1)
        if p in ("AF", "BF"):
            add("BF" if p == "AF" else "AF", "turn", 1j if p == "AF" else -1j)
    return {(tag, y): amp for (tag, y), amp in out.items() if amp
            and not any(x in "AB" and z in "AB" for x, z in zip(y, y[1:]))}


def cuts(bits, left, right, m, n):
    out = Counter()
    k = len(bits)
    for port, (state, r, near, far) in enumerate(((left, m, 0, k), (right, n, k, 0))):
        def add(new_state, tag, amp, data=bits):
            a, b = (left, new_state) if port else (new_state, right)
            if a and b and a[0] >= b[0]:
                return
            out[tag, render(data, a, b)] += amp

        if not state:
            add((near, r), "release", 1)
            continue
        i, q = state
        other = "B" if q == "A" else "A"
        if not i:
            add(state, "cost", 1)
        if i == near and q == r:
            add(None, "release", 1)
        if i == far:
            add((i, other), "turn", 1 if port else (1j if q == "A" else -1j))
        for delta in (-1, 1):
            d = i + delta
            if d < 0 or d > k:
                continue
            j = min(i, d)
            z = (-1)**int(bits[j])
            add((d, q), "hop", -z if q == "A" else -1)
            if delta == 1:
                amp = 1 if q == "A" else -z
            else:
                amp = z if q == "A" else 1
            flip = bits[:j] + str(1 - int(bits[j])) + bits[j + 1:]
            add((d, other), "read", amp, flip)
    return dict(out)


if __name__ == "__main__":
    print("bits    cases    nonzero-entries")
    for k in range(1, 6):
        labels = [None] + list(product(range(k + 1), "AB"))
        codes = set()
        cases = entries = 0
        for xs in product("01", repeat=k):
            bits = "".join(xs)
            for left, right in product(labels, repeat=2):
                if left and right and left[0] >= right[0]:
                    continue
                w = render(bits, left, right)
                assert w not in codes
                codes.add(w)
                for m, n in product("AB", repeat=2):
                    p = physical(w, m, n)
                    c = cuts(bits, left, right, m, n)
                    assert c == p, (w, m, n, p, c)
                    cases += 1
                    entries += len(p)
        print(f"{k:4} {cases:8} {entries:18}")
