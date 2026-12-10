"""Markdown face table from faces.json: domain-length sets Z0, Z1 (proved description of the
ground language: alternating 0/1 domains with lengths in Z0, Z1, plus the uniform strings
when 000 / 111 are tight), growth constant and its polynomial."""
import json
import numpy as np
from faces import adj
F = json.load(open('faces.json'))
def Z(E, c):
    o = '1' if c == '0' else '0'
    z = []
    if o + c + o in E: z.append('1')
    if o + c + c in E and c + c + o in E:
        z.append('>=2' if c*3 in E else '2')
    return '{' + ','.join(z) + '}' if z else '-'
rows = []
for o in F:
    A, E = adj(o['face'])
    p = ' '.join('%+d' % round(c) for c in np.poly(A))  # integer coeffs of det(x-A), x^4 first
    rows.append('| %d | {%s} | %s | %s | %s | %.6f | %.4f | %s | `%s` |' % (
        o['dim'], ','.join(o['face']), ' '.join(o['tight_edges']), Z(E, '0'), Z(E, '1'),
        o['rho'], o['entropy'], o['closed_walks_L6_18'][-1], p))
print('| dim | face (cycles) | tight triples | Z0 | Z1 | growth rho | entropy/site | #GS L=18 | charpoly of A_S |')
print('|---|---|---|---|---|---|---|---|---|')
print('\n'.join(rows))
