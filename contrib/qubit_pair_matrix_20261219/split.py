"""Matched quadrature differences. Use columns of fits.csv without averaging sectors."""
import csv
from collections import defaultdict
from itertools import groupby

from blocks import SETS, WINDOWS

K = ["Y2", "X3", "YR"]
B = ["X2", "Y3"]


def limits(vals):
    x = list(vals)
    return f"[{min(x):+.6f}, {max(x):+.6f}]"


def main():
    with open("fits.csv", encoding="utf8") as fd:
        for tag, entries in groupby(csv.DictReader(fd), key=lambda v: v["tag"]):
            rows = defaultdict(dict)
            for v in entries:
                assert v["probe"] not in rows[v["row"]]
                rows[v["row"]][v["probe"]] = v
            assert set(rows) == {x+str(w+1) for x in SETS for w in range(len(WINDOWS))}
            print(tag)
            if tag.startswith("four"):
                for probes in [K, B]:
                    print(*probes, limits(float(d[t]["p"]) for d in rows.values()
                                          for t in probes))
                for col in "p p1 p3 line low high".split():
                    print("min(B)-max(K)", col, limits(
                        min(float(d[t][col]) for t in B)-max(float(d[t][col]) for t in K)
                        for d in rows.values()))
            for col in "qfree pfree rms rmsfree rmssum".split():
                print("normal", col, limits(float(d[t][col]) for d in rows.values()
                                            for t in ["P2", "P3"]))


if __name__ == "__main__":
    main()
