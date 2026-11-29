"""Exhaustive physical support tests and small-ring grammar audit."""
from itertools import product
from pathlib import Path
import argparse
import json


LETTERS = ("L0", "L1", "R0", "R1", "W", "A", "B")
CHARGE = dict(zip(LETTERS, (0, 2, 0, 2, 0, -1, 1)))


def boundary(a, b):
    return not a.startswith("L") and not b.startswith("R")


def rules():
    moves = []
    for h, bit in product(("W", "A", "B"), "01"):
        moves.append(((h, "R"+bit), ("L"+bit, h)))
    moves += [(("W", "W"), ("B", "A")), (("W", "W"), ("A", "B")),
              (("A", "R1"), ("B", "R0"))]
    for orientation in "LR":
        moves.append(((orientation+"0", orientation+"1"), (orientation+"1", orientation+"0")))
    return moves + [(b, a) for a, b in moves]


def support_checks():
    ncontext = 0
    for source, dest in rules():
        assert sum(CHARGE[x] for x in source) == sum(CHARGE[x] for x in dest)
        assert sum(x in "WAB" for x in source) == sum(x in "WAB" for x in dest)
        for l, r in product(LETTERS, repeat=2):
            s = (l,)+source+(r,)
            t = (l,)+dest+(r,)
            assert [boundary(a, b) for a, b in zip(s, s[1:])] == [boundary(a, b) for a, b in zip(t, t[1:])]
            assert [a.startswith("L") and b.startswith("R") for a,b in zip(s, s[1:])] == [
                a.startswith("L") and b.startswith("R") for a,b in zip(t, t[1:])]
            ncontext += 1
    return ncontext


def factor_grammar(length):
    counts = dict(no_boundary=0, live_factors=0, headless_factors=0)
    for word in product(LETTERS, repeat=length):
        tags = [s[0] if s not in ("A", "B", "W") else "H" for s in word]
        start = [i for i in range(length) if boundary(word[i-1], word[i])]
        if not start:
            assert set(tags) in ({"L"}, {"R"})
            counts["no_boundary"] += 1
            continue
        for i, j in zip(start, start[1:]+[start[0]+length]):
            piece = "".join((tags+tags)[i:j])
            if "H" in piece:
                assert piece == "L"*piece.count("L")+"H"+"R"*piece.count("R")
                counts["live_factors"] += 1
            else:
                assert piece.count("L") and piece.count("R")
                assert piece == "L"*piece.count("L")+"R"*piece.count("R")
                counts["headless_factors"] += 1
    return counts


def gauge_swaps(n):
    tests = 0
    for data in product((0, 1), repeat=n):
        for j in range(n+1):
            for i in range(n-1):
                if data[i] != data[i+1] and (j <= i or j >= i+2):
                    changed = data[:i]+(data[i+1], data[i])+data[i+2:]
                    assert sum(data[:j]) % 2 == sum(changed[:j]) % 2
                    tests += 1
            if j < n:
                assert (-1)**(sum(data[:j])+sum(data[:j+1])+data[j]) == 1
    return tests


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = dict(d=7, conjugate_offdiagonal_supports=len(rules())//2,
                  four_site_contexts=support_checks(),
                  grammar={L: factor_grammar(L) for L in range(2, 5)},
                  signed_swap_cases={n:gauge_swaps(n) for n in range(1, 6)})
    args.output.write_text(json.dumps(result, indent=2)+"\n")
