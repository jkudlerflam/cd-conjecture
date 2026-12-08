"""Exact local checks for the trimer lower bound, using the four occupancy types."""
from fractions import Fraction
from itertools import product
import json


OCCUPANCIES = ("d", "W", "s", "X")
HEADS = {"s", "X"}
MATERIAL = HEADS | {"W"}


def check_contexts():
    alpha = Fraction(1, 4)
    checked = 0
    for previous, site, following, last in product(OCCUPANCIES, repeat=4):
        high = ((site in HEADS and following in HEADS)
                or (site == "s" and following == "W"))
        bridge_input = site == "s" and following == "W" and last in MATERIAL
        bridge_output = previous == "W" and site == "s" and following in MATERIAL
        assert int(bridge_input) + int(bridge_output) <= 2*int(high)

        reserve = site == "s" and following == "W" and last == "d"
        first_port_edge = site == "X" and following == "s"
        second_port_edge = previous == "X" and site == "s" and following in MATERIAL
        assert int(first_port_edge) + int(second_port_edge) <= int(high)
        if reserve:
            assert high and not first_port_edge
        total = alpha*reserve + first_port_edge + (1-alpha*reserve)*second_port_edge
        assert total <= int(high)
        checked += 1

    for following, last in product(OCCUPANCIES, repeat=2):
        reserve = following == "W" and last == "d"
        target_cost = 1 + int(following in MATERIAL) - alpha*reserve
        debit = 1 + int(following == "d") + alpha*reserve/(2-alpha)
        assert 2/target_cost == debit
    return checked


def check_ring(length):
    checked = 0
    for word in product(OCCUPANCIES, repeat=length):
        cyclic = word + word[:3]
        pairs = sum(cyclic[i:i+2] == ("W", "W") for i in range(length))
        ends = sum(cyclic[i:i+3] == ("W", "W", "d") for i in range(length))
        motifs = sum(cyclic[i:i+4] == ("W", "W", "W", "d") for i in range(length))
        assert pairs + ends <= word.count("W")
        assert 3*motifs <= word.count("W") and motifs <= word.count("d")
        checked += 1
    return checked


def check_scale(t):
    h, penalty, port = t**-3, t**-12, t**5
    scale = port**2*h**2/(4*penalty**2)
    reduced = penalty-2*h
    ratio, alpha = reduced/penalty, 4*h*h/reduced
    epsilon = 8/(h*ratio)
    coefficient = 16/(ratio**2*(2-alpha))
    assert reduced > 0 and 0 < alpha < 1
    assert port**2*(1/reduced-1/penalty) == epsilon*scale
    assert port**2/reduced * alpha/(2-alpha) == coefficient*scale
    return dict(t=str(t), positive_reduced_penalty=True, exact_coefficients_match=True)


if __name__ == "__main__":
    print(json.dumps(dict(occupancy_types=OCCUPANCIES, local_contexts=check_contexts(),
                          cyclic_words={n: check_ring(n) for n in (4, 5, 6)},
                          scale_checks=[check_scale(Fraction(1, d)) for d in (2, 4, 16)]),
                     indent=2))
