"""All needed Pauli expectations as integer coefficient pairs in 1, sqrt(2)."""

from itertools import product


SUPPORT = {"0000": 1, "1011": 0, "1101": 0}  # sqrt(2) ** value / 2


def expect(word):
    out = [0, 0]
    for x, r in SUPPORT.items():
        phase = 1
        y = ""
        for b, p in zip(x, word):
            if p in "ZY" and b == "1":
                phase *= -1
            if p == "Y":
                phase *= 1j
            y += str(int(b) ^ (p in "XY"))
        if y in SUPPORT:
            k = r + SUPPORT[y]
            out[k % 2] += phase * (2 if k == 2 else 1)
    return tuple(out)


if __name__ == "__main__":
    alpha = ["XI", "ZX"]
    tilde = ["YZ", "IY"]  # ignore the overall minus
    vanish = {"ZZZZ"}
    for a in alpha + tilde:
        vanish.update({a+"II", "II"+a})
    for x, y in product(alpha, tilde):
        vanish.update({x+y, "ZZ"+x, y+"ZZ"})
    for p in sorted(vanish):
        assert expect(p) == (0, 0), p
    for p in ("ZZII", "IIZZ"):
        assert expect(p) == (2, 0)
    assert expect("IIII") == (4, 0)
    SUPPORT = {"0000": 1, "0111": 0, "1110": 0}
    for p in vanish:
        assert expect(p) == (0, 0), p
    for p in ("ZZII", "IIZZ"):
        assert expect(p) == (2, 0)
    assert expect("IIII") == (4, 0)
    print("vanishing words", len(vanish))
    print(" ".join(sorted(vanish)))
    print("left and right parities 1/2, joint parity 0")
