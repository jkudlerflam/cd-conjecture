"""Six-bit alignment check for the five-state alphabet. Python 3, no dependencies."""
from itertools import product
from seven import WORDS, factors


def check():
    phases = [{(x+y)[i:i+6] for x, y in product(WORDS, repeat=2)}
              for i in range(5)]
    good = factors(6)
    assert sum(map(len, phases)) == len(good)
    joined = {x+y[-1] for x, y in product(good, repeat=2) if x[1:] == y[:-1]}
    switches = joined - factors(7)
    assert switches == {'0100100', '1100101'}
    print('phase sizes', list(map(len, phases)), 'joins', len(joined),
          'switches', sorted(switches))
    n = 0
    for bits in product('01', repeat=8):
        x, y = ''.join(bits[:4]), ''.join(bits[4:])
        word = x+'10010'+y
        if '01111' in word:
            continue
        moved = x+'01111'+y
        assert [i for i in range(9) if moved[i:i+5] == '01111'] == [4]
        assert 1-(int(x[-1])-int(y[0]))**2 == int(x[-1] == y[0])
        n += 1
    print('clean surroundings', n)


if __name__ == '__main__':
    check()
