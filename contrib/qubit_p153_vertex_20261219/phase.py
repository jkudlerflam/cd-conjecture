"""Run the predeclared folded tests on a phase-1.53 measurement."""
import argparse
import json
from pathlib import Path

# Load the local common.py before the measurement driver adds the
# four-term analysis directory (which also contains a common.py).
import common
from audit import archived
import holdout
import lower
import minimax
import solve
import support
from threshold import unrestricted
from band import problem
from validate_solution import check, test, errors, predict


def checks(L, rows):
    print("phase 1.53 length", L)
    lower.report(rows)
    print("one-pair support for joint error")
    support.summary(rows)
    print("common reciprocal speed, independent flux moment")
    common.summary(L, rows)
    print("unrestricted reciprocal speeds, any multiplicity")
    for metric in ("raw", "unit"):
        p = problem(L, rows, metric=metric)
        print(metric, *(f"{v:.8f}" for v in unrestricted(p)))
    print("worst-channel support errors")
    minimax.summary(L, rows)


def fit(L, rows, search=False):
    path = Path(f"phase{L}.json")
    if search:
        result = solve.summary(L, rows)
        withheld = holdout.summary(L, rows)
        path.write_text(json.dumps(dict(fits=result, holdout=withheld), indent=2)+"\n")
    else:
        obj = json.loads(path.read_text())
        result, withheld = obj["fits"], obj["holdout"]
        test(L, rows, True)
        check(L, rows, result, True)
        holdout.summary(L, rows, stored=withheld)


def transfer(L, rows):
    source = 384-L
    result = json.loads(Path(f"phase{source}.json").read_text())["fits"]
    for metric in ("raw", "unit"):
        for kind in ("balanced", "free"):
            sol = result[f"all {metric} 2 {kind}"]
            err = errors(rows, predict(L, sol, True), "all", metric)
            print("train", source, "predict", L, metric, kind, f"{err:.7g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("length", type=int, choices=(128, 256))
    parser.add_argument("action", choices=("bounds", "fit", "check", "transfer"))
    args = parser.parse_args()
    L, rows = archived(args.length)
    if args.action == "bounds":
        checks(L, rows)
    elif args.action == "transfer":
        transfer(L, rows)
    else:
        fit(L, rows, args.action == "fit")
