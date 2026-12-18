"""Closed formula against brute force over gap pairs and alignments."""


def contacts(m, k):
    D = 1 << (m-1).bit_length()
    return D+1+(k-D-1) % m, D+1+(-k-D-1) % m


def span(m, k):
    g, h = contacts(m, k)
    return 1+min(max(g, h+k), max(g+m-k, h))


if __name__ == "__main__":
    for m in range(3, 65):
        values = []
        D = 1 << (m-1).bit_length()
        for k in range(1, m//2+1):
            # The optimum has width below 4m, so this search includes it.
            brute = min(1+max(a, shift+b)-min(0, shift)
                        for a in range(D+1, 4*m+1) if a % m == k
                        for b in range(D+1, 4*m+1) if b % m == -k % m
                        for shift in range(-4*m+k, 4*m+1, m))
            assert brute == span(m, k)
            s = D-m
            assert brute == 2*m+1+(0 if k > s else k if s < m-k else m)
            values.append(brute)
        assert max(values) == (3*m+1 if 2*(D-m) >= m else m+D+1)
        if m <= 16:
            print(m, values)
