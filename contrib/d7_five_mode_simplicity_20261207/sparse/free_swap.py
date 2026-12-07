"""Cover a full remaining complex swap with two physical fields in a finite box."""
import argparse
from collections import Counter
from fractions import Fraction as F
import json
from pathlib import Path

from deletion import OLD, cases, check_physical, cover, ctx, harmonics, parameter_rows


def verify(rows, i, centers, free, radius, max_depth):
    centers = list(map(F, centers))
    start = [(c-radius, c+radius) for c in centers[:2]]
    pending = [(start, 0)]
    depths, harmonics_used, complex_depths = Counter(), Counter(), Counter()
    while pending:
        fields, depth = pending.pop()
        center = [(l+h)/2 for l, h in fields] + [F(0), F(0)]
        widths = [(h-l)/2 for l, h in fields] + [F(0), F(0)]
        phase = parameter_rows(rows, center, widths, free)
        charts = []
        for chart, s in ((-1, 1), (0, -1), (0, 1), (1, 1)):
            result = cover(phase, chart, free, 36, s)
            if "covered_fraction" not in result:
                break
            charts.append(result)
        else:
            depths[depth] += 1
            for report in charts:
                harmonics_used.update(report["leaves_by_witness_q"])
                complex_depths[report["maximum_depth"]] += 1
            continue
        if depth >= max_depth:
            return {"unresolved_fields": [[str(l), str(h)] for l, h in fields],
                    "unresolved_parameters": result, "field_depth": depth}
        axis = max(range(2), key=lambda k: fields[k][1]-fields[k][0])
        l, h = fields[axis]
        mid = (l + h) / 2
        for part in ((l, mid), (mid, h)):
            child = fields[:]
            child[axis] = part
            pending.append((child, depth+1))
    assert sum(F(v, 2**d) for d, v in depths.items()) == 1
    return dict(deleted_swap="LL" if i == 2 else "RR", remaining_swap="entire complex plane",
                field_centers=[str(c) for c in centers[:2]], field_halfwidth=str(radius),
                field_box_fraction="1", field_box_depths=dict(sorted(depths.items())),
                largest_phase_chart_depth=max(complex_depths),
                complex_charts=sum(complex_depths.values()),
                joint_leaves_by_witness_q=dict(sorted(harmonics_used.items())),
                excludes_ten_unit_roots_counting_multiplicity=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--radius", type=F, default=F("0.005"))
    p.add_argument("--max-depth", type=int, default=10)
    p.add_argument("--cases", nargs="*")
    p.add_argument("--output", type=Path)
    args = p.parse_args()
    if args.radius <= 0:
        raise ValueError("require positive field radius")
    ctx.prec = 256
    center = json.loads((OLD / "witnesses" / "five_modes.json").read_text())
    rows = harmonics(center["mass"])
    report = dict(mass=center["mass"], precision_bits=ctx.prec,
                  independent_grid_determinant_checks=check_physical(rows, center["mass"]),
                  field_coordinates=["uL", "uR"], cases={})
    for name, i, centers, free in cases(center):
        if not name.endswith("_free_swap") or args.cases and name not in args.cases:
            continue
        report["cases"][name] = result = verify(rows, i, centers, free, args.radius, args.max_depth)
        print(name, result, flush=True)
    if args.output:
        args.output.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
