"""Range-seven obstructions for the seven- and eight-state sparse bonds."""
from collections import Counter
from six import books, obstruction

COMMON = [(b+h, h+b) for b in '01' for h in 'ABXY'] + [('A1', 'B0')]
TRIMER = COMMON + [('WA', 'WX'), ('WB', 'WY'), ('AW', 'WA'), ('BW', 'WB'),
                   ('WW', 'XB'), ('WW', 'YA')]
WALL = COMMON + [('PA', 'PX'), ('PB', 'PY'), ('0P', 'XQ'), ('YP', '0Q'),
                 ('P0', 'QA'), ('PB', 'Q0')]


def cases():
    yield '01ABXYW', '0011220', TRIMER
    yield '01ABXYPQ', '00112203', WALL


if __name__ == '__main__':
    for letters, classes, base in cases():
        for exchange in (True, False):
            rules = base + [('01', '10')] if exchange else base
            counts = {(7, True): (144, 12200, 24, 0),
                      (7, False): (144, 14760, 24, 0),
                      (8, True): (0, 27120, 624, 0),
                      (8, False): (0, 29936, 1776, 0)}
            for n in range(3, 7):
                seq = books(n, rules, letters, dict(zip(letters, classes)))
                stats = Counter(obstruction(w, rules) for w in seq)
                print(len(letters), exchange, n, sum(stats.values()), dict(stats),
                      flush=True)
                assert sum(stats.values()) == counts[len(letters), exchange][n-3]
                assert not stats["survives"]
