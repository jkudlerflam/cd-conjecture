"""Minimum chord between distinct unordered Fermi-momentum pair sums (incl. doubles), from bands_*.json."""
import json, glob
from itertools import combinations_with_replacement, combinations
import numpy as np
res = {}
for f in sorted(glob.glob("bands_*.json")):
    for s in json.load(open(f)):
        k = s["k"]
        sums = [(a, b, k[a]+k[b]) for a, b in combinations_with_replacement(range(len(k)), 2)]
        best = min(((abs(2*np.sin((x[2]-y[2])/2)), x[:2], y[:2]) for x, y in combinations(sums, 2)), key=lambda t: t[0])
        res[s["member"]] = dict(min_pair_sum_chord=best[0], pairs=[best[1], best[2]])
        print(s["member"], "%.3e" % best[0], best[1], best[2])
json.dump(res, open("data/pairsums.json", "w"), indent=1)
