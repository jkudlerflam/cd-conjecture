"""Scan terminating-decimal imaginary swaps on refined physical reciprocal points."""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "certificate"))
from certify import certify, ctx


def physical(row, left_phase, right_phase):
    mu, eta, left, right = row["real_controls"]
    return dict(n=7, mass=row["mass"], mu=mu, eta=eta,
                kappaL=[left, left_phase], kappaR=[right, right_phase])


def scan(rows):
    ctx.prec = 384
    records = []
    for row in rows:
        best, max_count = None, 0
        for exp in range(5, 29):
            for a,b in [(0,1), (1,0), (1,-1)]:
                data = physical(row, str(a)+"e-"+str(exp), str(b)+"e-"+str(exp))
                ans = certify(data, 96)
                count = ans["real_fermi_points"]
                max_count = max(max_count, count)
                if count >= 10 and ans["all_pair_sums_distinct"]:
                    chord = float(ans["minimum_pair_sum_chord_lower_bound"])
                    rec = dict(data=data, chord=chord, count=count, speed=ans["minimum_abs_cell_velocity_lower_bound"])
                    if best is None or (count, chord) > (best["count"], best["chord"]):
                        best = rec
        records.append(dict(mass=row["mass"], maximum_count=max_count, best=best))
        print(row["mass"][:14], max_count, (best["chord"],best["speed"]) if best else None, flush=True)
    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("refined", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    report = scan(json.loads(args.refined.read_text())["refined"])
    args.output.write_text(json.dumps(report,indent=2)+"\n")
