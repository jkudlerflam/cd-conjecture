"""Return from mass-interpolated seeds to the physical seven-bit Bloch matrix."""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "inverse"))
from size_continuation import A, SizePath, carrier, column, ctx


def refine(seeds, bits=384):
    ctx.prec = bits
    default_path = SizePath(0, "0")
    hits, rejected = [], 0
    for row in seeds:
        m = A(str(row["mass"]))
        path = (SizePath(0, "0", nodes=[A(str(x)) for x in row["nodes"]])
                if "nodes" in row else default_path)
        try:
            scale = carrier(7, m)[2]
            v = column([m, *(A(str(x))/scale for x in row["controls"])])
            v, steps, _, _ = path.refine(A(1), v, tol=1e-47, allowed=28)
            result = path.diagnostics(A(1), v)
        except (ValueError, ZeroDivisionError):
            rejected += 1
            continue
        if any(abs(float(result["mass"])-float(x["mass"])) < 1e-9 and
               max(abs(float(a)-float(b)) for a,b in
                   zip(result["real_controls"],x["real_controls"])) < 1e-9 for x in hits):
            continue
        result.update(seed_mass=row["mass"], seed_controls=row["controls"],
                      newton_steps=len(steps))
        hits.append(result)
    return dict(bits=bits, seed_count=len(seeds), rejected_seeds=rejected, refined=hits)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seeds", type=Path)
    parser.add_argument("--bits", type=int, default=384)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    report = refine(json.loads(args.seeds.read_text()), args.bits)
    args.output.write_text(json.dumps(report, indent=2)+"\n")
    print([(r["mass"][:11], r["other_real_cosines"]) for r in report["refined"]])
