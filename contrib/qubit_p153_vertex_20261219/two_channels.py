"""Keep flux outside the objective, aggregate C and H with equal squared weights."""
from argparse import ArgumentParser
import json
from pathlib import Path
import numpy as np
from numpy.linalg import norm

from audit import archived
from band import problem
from flint import arb
from folded import normalize
from holdout import TwoChannel
from spread import common, ratio
from threshold import boundary, unrestricted
from tilt_bound import Tilt
from validate_solution import predict


def fit(L, rows, search):
    path = Path(f"two{L}.json")
    sols = {} if search else json.loads(path.read_text())
    for metric in ("raw", "unit"):
        for mode in ("balanced", "free"):
            key = metric+" "+mode
            q = TwoChannel(L, rows[0], rows[1], 1, metric, True, mode)
            if search:
                sols[key] = q.solution(starts=16)
            sol = sols[key]
            w = normalize(rows, "all", metric)
            pred = predict(L, sol, True)
            errors = [norm((x-y)*t) for x, y, t in zip(rows, pred, w)]
            score = norm(errors[:2])/np.sqrt(2)
            assert abs(score-sol["error"]) < 1.e-10
            print(key, f"error {score:.8f} parts", *(f"{e:.8f}" for e in errors[:2]),
                  "speeds", *(f"{v:.8g}" for v in np.ravel(sol["speeds"])))
            # Interchange both speeds and columns to reverse a pair.
            F = np.array(sol["F"])
            V = np.array(sol["speeds"])
            err = []
            for i, j in np.ndindex(2, 2):
                f, v = F.copy(), V.copy()
                for t, flip in enumerate((i, j)):
                    if flip:
                        f[t] = f[t, :, ::-1].copy()
                        v[t] = v[t, ::-1].copy()
                a, b, c = predict(L, dict(F=f, speeds=v), True)
                np.testing.assert_allclose(a, pred[0], rtol=1.e-11, atol=1.e-12)
                np.testing.assert_allclose(b, pred[1], rtol=1.e-11, atol=1.e-12)
                err.append(norm((c-rows[2])*w[2]))
            print("held flux", *(f"{e:.8f}" for e in sorted(err)))
    if search:
        path.write_text(json.dumps(sols, indent=2)+"\n")


def bounds(L, rows):
    for metric in ("raw", "unit"):
        p = problem(L, rows, metric=metric, flux=False)
        print(metric, "any reciprocal", *unrestricted(p), flush=True)
        common(p, high=.08)
        for eps in (.06, .10):
            ratio(p, eps, high=.08)
            a = boundary(p, eps, True, 1000000, .08)
            b = boundary(p, eps, False, 1000000, .08)
            print(eps, "slow", *(x/1.e6 for x in a), "fast", *(x/1.e6 for x in b))
    for r, eps in ((1.5, .10), (2, .051), (2.25, .033)):
        q = Tilt(L, rows, r, channels=2)
        print("global spread", r, "at", eps, "pieces depth", *q.cover(eps, .05), flush=True)
    # Retain the original 128-site budget. The 256-site two-channel
    # witness clears 3%, and the separating tests are data dependent.
    tests = ((1.10, .033),) if L == 128 else ((1.045, .030), (1.10, .024), (1.20, .018))
    for r, eps in tests:
        q = Tilt(L, rows, r, channels=2)
        assert q.verify(arb(0), None, arb(str(eps)))
        print("within-pair spread", r, "at", eps)


if __name__ == "__main__":
    args = ArgumentParser()
    args.add_argument("length", type=int, choices=(128, 256))
    args.add_argument("task", choices=("fit", "check", "bounds"))
    opt = args.parse_args()
    L, rows = archived(opt.length)
    if opt.task == "bounds":
        bounds(L, rows)
    else:
        fit(L, rows, opt.task == "fit")
