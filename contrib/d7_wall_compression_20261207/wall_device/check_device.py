"""Shortest word returns and rational sufficient trimer selector inequalities."""

import json
from collections import defaultdict
from fractions import Fraction


def word_edges(q):
    rules = [(s + b, b + s) for s in 'ABXY' for b in '01']
    rules += [('WA', 'WX'), ('WB', 'WY'), ('A1', 'B0'),
              ('0W', 'X' + q), ('YW', '0' + q), ('W0', q + 'A'),
              ('WB', q + '0'), (q + 'W', 'W' + q)]
    edges = defaultdict(set)
    for left, right in rules:
        edges[left].add(right)
        edges[right].add(left)
    return edges


def shortest(q, source, targets):
    edges = word_edges(q)
    frontier = {source: ([source], 1)}
    seen = {source}
    saved = {}
    for distance in range(1, 7):
        next_layer = {}
        for word, (path, count) in frontier.items():
            for i in range(len(word) - 1):
                for pair in sorted(edges[word[i:i+2]]):
                    other = word[:i] + pair + word[i+2:]
                    if other in seen:
                        continue
                    if other in next_layer:
                        old_path, old_count = next_layer[other]
                        next_layer[other] = old_path, old_count + count
                    else:
                        next_layer[other] = path + [other], count
        for target in sorted(targets.keys() & next_layer.keys()):
            sample, n_paths = next_layer[target]
            assert (distance, n_paths) == targets[target]
            saved[target] = {'arrows': distance, 'shortest_paths': n_paths,
                             'sample': sample}
        if len(saved) == len(targets):
            return saved
        seen.update(next_layer)
        frontier = next_layer
    raise AssertionError(f'unreached targets {targets.keys() - saved.keys()}')


def sufficient_scale(n):
    a = 4
    D = 2
    while True:
        B = Fraction(2, D**(2*n+2)) + Fraction(4**n, D**(2*n+1))
        b = Fraction(2, 3*(2*D+2*a+4)**(2*n))
        kappa = 5*B
        lower_F = Fraction(1, 2*a+D)
        lower_rho = (2*lower_F-n*kappa)/3
        lower_nu = lower_rho-kappa
        lower_dimer_slack = (4*lower_F+n*kappa)/3
        if (lower_nu > 0 and 2*b > n*kappa+4*B and
                lower_rho > n*kappa+4*B and lower_dimer_slack > n*kappa+2*B):
            return {'n': n, 'D': D, 'bounds_pass': True}
        D *= 2


def main():
    ports = {}
    for q, singleton, triplet in [('B', '000W00', '00WWW0'),
                                  ('Y', '00W000', '0WWW00')]:
        ports[q] = {
            'channels': shortest(q, '0WW0', {'XWWB': (3, 1), 'YWWA': (3, 1)}),
            'split': shortest(q, '00WW', {'0W0W': (4, 1)}),
            'run_lengths': shortest(q, '00WW00', {singleton: (4, 1), triplet: (4, 1)})}
    print(json.dumps({'letter_key': {'X': 'X_A', 'Y': 'X_B'}, 'dimer': ports,
                      'sufficient_D_for_selector_only': [sufficient_scale(n)
                                                         for n in (1, 2, 3, 8)]}, indent=2))


if __name__ == '__main__':
    main()
