"""Check shared-zero leakage against the actual d9 bond and the one-rail resolvent minor."""
import argparse
from collections import defaultdict, deque
from fractions import Fraction
import importlib.util
from itertools import product
import json
from pathlib import Path


def shared(letter):
    return "Z" if letter in ("L0", "R0") else letter


def literal_quotient_support():
    path = Path(__file__).resolve().parents[2] / "markerless_all_n_20261118" / "model.py"
    spec = importlib.util.spec_from_file_location("modified_nine_state_bond", path)
    model = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(model)
    matrix, _, _ = model.bond(dict(q=0.2, w=0.4, lam=0.3, g=0.2, td=0.1,
                                  Delta=3, D=10, phiA=0.2))
    sources = defaultdict(list)
    for i, row in enumerate(matrix):
        for j, amplitude in enumerate(row):
            if i != j and amplitude:
                old = tuple(shared(model.LET[k]) for k in divmod(j, 9))
                new = tuple(shared(model.LET[k]) for k in divmod(i, 9))
                sources[old, new].append(complex(amplitude))
    edges = {edge for edge, amplitudes in sources.items() if abs(sum(amplitudes)) > 1e-12}
    return sources, edges, set(model.HEADS)


def neighbors(word, edges):
    for k in range(len(word) - 1):
        for before, after in edges:
            if word[k:k+2] == before:
                yield word[:k] + after + word[k+2:]


def shortest_count(initial, final, edges):
    queue = deque([initial])
    distance, count = {initial: 0}, {initial: 1}
    while queue:
        here = queue.popleft()
        if here == final:
            return distance[here], count[here]
        for there in neighbors(here, edges):
            if there not in distance:
                distance[there] = distance[here] + 1
                count[there] = count[here]
                queue.append(there)
            elif distance[there] == distance[here] + 1:
                count[there] += count[here]
    raise AssertionError("leaked word unreachable")


def shared_zero():
    sources, edges, heads = literal_quotient_support()
    # Vertical cut immediately after the first displayed letter.
    paths = {0: [("W", "W", "Z"), ("W", "Z", "W"), ("Z", "W", "W")],
             1: [("W", "W", "R1"), ("XB", "A", "R1"), ("XB", "B", "Z"),
                 ("XB", "Z", "B"), ("Z", "XB", "B")]}
    local = []
    for bit, path in paths.items():
        for before, after in zip(path, path[1:]):
            indices = [j for j in range(3) if before[j] != after[j]]
            i, j = indices
            assert j == i + 1
            edge = before[i:j+1], after[i:j+1]
            assert edge in edges and len(sources[edge]) == 1
        steps, number = shortest_count(path[0], path[-1], edges)
        local.append({"first_bit": bit, "path": [list(w) for w in path],
                      "minimum_steps_on_open_triple": steps, "number_of_shortest_paths": number})
    examples = 0
    for m, n in product(range(1, 5), repeat=2):
        for a in product(range(2), repeat=m):
            for b in product(range(2), repeat=n):
                left = tuple("L1" if x else "Z" for x in a)
                right = tuple("R1" if x else "Z" for x in b[1:])
                path = [left + w + right for w in paths[b[0]]]
                for before, after in zip(path, path[1:]):
                    assert after in neighbors(before, edges)
                left_heads = sum(x in heads for x in path[-1][:m+1])
                right_heads = sum(x in heads for x in path[-1][m+1:])
                assert (left_heads, right_heads) == (0, 2)
                examples += 1
    letters = {shared(x) for x in ("L0", "L1", "R0", "R1", *heads)}
    for x, y in product(letters, repeat=2):
        word = (x, "L1", "R1", y)
        for other in neighbors(word, edges):
            assert other[1:3] == ("L1", "R1")
    return {"payload_examples": examples, "open_triples": local, "permanent_wall_contexts": len(letters)**2}


def endpoint_entries(d, w):
    # Left and right columns of the inverse of a positive tridiagonal matrix.
    size = len(d)
    def solve(b):
        diagonal, rhs = d[:], b[:]
        for j in range(1, size):
            ratio = w[j-1]/diagonal[j-1]
            diagonal[j] -= ratio*w[j-1]
            rhs[j] += ratio*rhs[j-1]
        x = [Fraction(0)]*size
        x[-1] = rhs[-1]/diagonal[-1]
        for j in reversed(range(size - 1)):
            x[j] = (rhs[j] + w[j]*x[j+1])/diagonal[j]
        return x
    first = solve([Fraction(i == 0) for i in range(size)])
    last = solve([Fraction(i == size - 1) for i in range(size)])
    assert first[-1] == last[0] and first[-1] != 0
    minor = first[0]*last[1] - first[1]*last[0]
    assert minor == last[0]/w[0]
    return str(minor)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    checks = []
    for n in range(2, 13):
        w = [Fraction(1 + j % 3, 2) for j in range(n)]
        d = [Fraction(6 + j % 4) for j in range(n + 1)]
        checks.append({"bits": n, "two_source_minor": endpoint_entries(d, w)})
    report = {"shared_zero": shared_zero(), "rational_path_checks": checks}
    encoded = json.dumps(report, indent=2) + "\n"
    if args.output:
        args.output.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
