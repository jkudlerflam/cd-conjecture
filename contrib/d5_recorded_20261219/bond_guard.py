"""Compare edits of a valid bit/tile word with the unchanged record."""
from itertools import product

TILE = "1AWWB0"


def legal(word):
    return set(word.replace(TILE, "")) <= set("01")


def check(width):
    base = TILE + "011010" + TILE * 2 + "1001" + TILE
    tally = 0
    changed = 0
    for pos in range(1, len(base)-width):
        for middle in product("01ABW", repeat=width):
            y = base[:pos]+"".join(middle)+base[pos+width:]
            if y == base or not legal(y):
                continue
            tally += 1
            if [i for i in range(len(y)) if y[i] == "A"] != [
                    i for i in range(len(base)) if base[i] == "A"]:
                changed += 1
    assert bool(changed) == (width == 4)
    print("width", width, "admissible replacements", tally, "changed markers", changed)


if __name__ == "__main__":
    for width in range(1, 5):
        check(width)
