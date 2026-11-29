"""Physical seven-state nearest-neighbour clock variants.

All amplitudes are in physical energy units. A directed matrix unit and its
Hermitian conjugate are listed once. The chemical-potential and charge
onsite vectors are split equally across the two bonds meeting a site.
"""

from dataclasses import dataclass
from itertools import product

import numpy as np


LETTERS = ('L0', 'L1', 'R0', 'R1', 'W', 'A', 'B')
INDEX = {letter: i for i, letter in enumerate(LETTERS)}
HEADS = ('W', 'A', 'B')
CHARGE = dict(zip(LETTERS, (0, 2, 0, 2, 0, -1, 1)))


@dataclass(frozen=True)
class Bond:
    vacuum_walk: float = 1
    active_walk: float = 1
    head_energy: float = 0
    active_gap: float = 0
    port_ab: complex = 0
    port_ba: complex = 0
    conversion_right: complex = 0
    conversion_left: complex = 0
    swap_ll: complex = 0
    swap_rr: complex = 0
    swap_rl: complex = 0
    field_l1: float = 0
    field_r1: float = 0
    field_charge_half: float = 0
    bias_vacuum_left: float = 0
    bias_vacuum_right: float = 0
    bias_active_interior: float = 0
    bad_lr_penalty: float = 0


def transitions(bond):
    """Return (input, output, amplitude) for each nonzero Hermitian pair."""
    rules = []
    for bit, head in product((0, 1), HEADS):
        value = bond.vacuum_walk if head == 'W' else bond.active_walk
        sign = (-1)**bit if head == 'A' else 1
        rules.append(((head, f'R{bit}'), (f'L{bit}', head), -sign*value))
    rules.extend([
        (('W','W'), ('A','B'), bond.port_ab),
        (('W','W'), ('B','A'), bond.port_ba),
        (('A','R1'), ('B','R0'), bond.conversion_right),
        (('L1','A'), ('L0','B'), bond.conversion_left),
        (('L0','L1'), ('L1','L0'), bond.swap_ll),
        (('R0','R1'), ('R1','R0'), bond.swap_rr),
        (('R0','L1'), ('R1','L0'), bond.swap_rl),
    ])
    return [rule for rule in rules if rule[2] != 0]


def onsite(bond, letter):
    return (bond.head_energy * (letter in HEADS)
            + bond.active_gap * (letter in ('A','B'))
            + bond.field_charge_half * CHARGE[letter]/2
            + bond.field_l1 * (letter == 'L1')
            + bond.field_r1 * (letter == 'R1'))


def diagonal(bond, left, right):
    return (bond.bad_lr_penalty * (left.startswith('L') and right.startswith('R'))
            - bond.bias_vacuum_left * (not left.startswith('L') and right == 'W')
            - bond.bias_vacuum_right * (left == 'W' and not right.startswith('R'))
            + bond.bias_active_interior * (left.startswith('L') and right in ('A','B')))


def matrix(bond):
    pairs = list(product(LETTERS, repeat=2))
    index = {pair: i for i, pair in enumerate(pairs)}
    h = np.zeros((49, 49), dtype=complex)
    for source, target, amplitude in transitions(bond):
        h[index[target], index[source]] += amplitude
        h[index[source], index[target]] += amplitude.conjugate()
    for i, (left, right) in enumerate(pairs):
        h[i, i] += (onsite(bond, left) + onsite(bond, right))/2
        h[i, i] += diagonal(bond, left, right)
    return h


def word_invariants(word):
    bonds = list(zip(word, word[1:]))
    return (sum(CHARGE[x] for x in word), sum(x in HEADS for x in word),
            tuple(a.startswith('L') and b.startswith('R') for a,b in bonds),
            tuple(not a.startswith('L') and not b.startswith('R') for a,b in bonds))


def check_all_contexts(bond):
    rules = transitions(bond)
    for source, target, _ in rules:
        for a, b in product(LETTERS, repeat=2):
            assert word_invariants((a,)+source+(b,)) == word_invariants((a,)+target+(b,))
    h = matrix(bond)
    assert np.array_equal(h, h.conj().T)
    return dict(d=7, hermitian_bond_shape=list(h.shape),
                nonzero_hermitian_transitions=len(rules),
                directed_offdiagonal_matrix_units=2*len(rules),
                directed_four_site_contexts=2*len(rules)*len(LETTERS)**2,
                violations=0)
