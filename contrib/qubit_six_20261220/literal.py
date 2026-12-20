"""Check exact reconstructed logical bonds directly from the 64 by 64 coefficients."""
from fractions import Fraction
from compiler import compile_bond, rotate, REAL, IMAG
from six import GOOD, PAIRS, WORDS, cost, weight


def parent(dense=True):
    real = [[0]*25 for i in range(25)]
    imag = [[0]*25 for i in range(25)]
    real[13][13] = 1
    for i in (19, 22):
        for j in (19, 22):
            real[i][j] = 1
    if dense:
        for i, j in REAL:
            real[i][j] += Fraction((7*i+11*j) % 13-6, 10**15)
            real[j][i] = real[i][j]
            if i < j:
                imag[i][j] = Fraction((3*i+5*j) % 13-6, 10**15)
                imag[j][i] = -imag[i][j]
        imag[0][24] = Fraction(1, 10**85)
        imag[24][0] = -imag[0][24]
    return real, imag


def check_matrix(s, h, r):
    x, y = s.physical(r)
    t = 49*r**4
    for i in range(64):
        assert all(x[i][j] == x[j][i] and y[i][j] == -y[j][i] for j in range(64))
        z = format(i, '06b')
        x[i][i] -= weight(z)*t*t+(z == '011011')*t+7*r*r*(z[:5] == '11010')
    for a, b, sign in [('111100', '111010', 1), ('111001', '110101', -1)]:
        i, j = int(a, 2), int(b, 2)
        assert x[i][j] == sign*7*r*t and y[i][j] == 0
        x[i][j] = x[j][i] = 0
    # Sum all three windows on an eight-bit segment. The coefficient G
    # is the block from good to bad six-bit windows, divided by t.
    u = {}
    er = dict.fromkeys(REAL, Fraction(0))
    ei = dict.fromkeys(IMAG, Fraction(0))
    for col, w in enumerate(PAIRS):
        for j in range(3):
            q = int(w[j:j+6], 2)
            for i in range(64):
                a, b = x[i][q], y[i][q]
                if not (a or b):
                    continue
                v = format(i, '06b')
                word = w[:j]+v+w[j+6:]
                if v in GOOD:
                    if word in PAIRS:
                        row = PAIRS.index(word)
                        if row <= col:
                            er[row, col] += a
                        if row < col:
                            ei[row, col] += b
                else:
                    assert weight(v) and word[3:5] != '01'
                    u.setdefault(word, []).append((col, a/t, b/t))
    for word, terms in u.items():
        prices = {cost(p+word+'01'+q) for p in WORDS for q in WORDS}
        assert len(prices) == 1
        price = prices.pop()
        for i, a, b in terms:
            for j, c, d in terms:
                if i <= j:
                    er[i, j] -= (a*c+b*d)/price
                if i < j:
                    ei[i, j] -= (a*d-b*c)/price
    hr, hi, den = rotate(*h)
    err = max(abs(v-Fraction(w, den)) for v, w in zip(
        list(er.values())+list(ei.values()), hr+hi))
    assert err == s.residual


if __name__ == '__main__':
    for dense, digits in [(False, 45), (True, 100)]:
        h = parent(dense)
        s = compile_bond(*h, digits=digits)
        for r in (2, 10**12):
            check_matrix(s, h, r)
        assert 10**digits*s.residual <= 1
        print('dense', dense, 'digits', digits, 'steps', s.iterations,
              'physical matrices checked', 2)
    real, imag = parent()
    real[0][0] += 1
    try:
        compile_bond(real, imag)
    except ValueError as exc:
        assert 'outside' in str(exc)
    else:
        raise AssertionError('missing neighbourhood check')
    print('out-of-neighbourhood input rejected')
