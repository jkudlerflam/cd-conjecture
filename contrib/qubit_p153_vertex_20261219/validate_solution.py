"""Recompute every fit from saved physical speeds, then predict omitted rows."""
import json
from pathlib import Path

import numpy as np
from numpy.linalg import norm
from folded import model, normalize, transform, subsets
from solve import Fit
from reference import BRANCHES, archived


def predict(L, sol, average):
    v = np.log(np.asarray(sol["speeds"]))
    assert np.all(np.isfinite(v))
    logs = np.stack([np.mean(v, axis=1), v[:, 0]-v[:, 1]], axis=1)
    return model(L, np.asarray(sol["F"]), logs, average)


def errors(rows, prediction, region, metric, holdout=False):
    weights = normalize(rows, region, metric)
    delta = tuple(b-a for a, b in zip(rows, prediction))
    sel = np.concatenate(subsets(region))
    if holdout:
        sel = ~sel
    score = norm(transform(delta, weights)[sel])/norm(transform(rows, weights)[sel])
    return score


def check(L, rows, result, average):
    worst = 0.
    for name, sol in result.items():
        region, metric, count, kind = name.split()
        pred = predict(L, sol, average)
        v = np.array(sol["speeds"])
        if kind == "balanced":
            assert (v[:, 0] == v[:, 1]).all()
        if kind == "equal":
            assert np.ptp(v) == 0.
        assert v.shape == (int(count), 2)
        direct = errors(rows, pred, region, metric)
        worst = max(worst, abs(direct-sol["error"]))
    assert worst < 1.e-11
    print("witness count", len(result), "largest score difference", f"{worst:.3g}")
    if not average:
        for key, sol in result.items():
            if "balanced" not in key:
                continue
            region, metric, *_ = key.split()
            z = np.array(sol["F"])
            S = np.array([1, 1, -1, -1])
            signed = (z[:, :, 0]+z[:, :, 1]*S)/2
            restricted = dict(sol, F=np.stack([signed, signed*S], axis=2))
            score = errors(rows, predict(L, restricted, False), region, metric)
            deviation = np.max(norm(z[:, :, 0]-z[:, :, 1]*S, axis=1))
            print("symmetry projection", region, metric, f"{deviation:.3g}", f"{score:.8f}")
            assert abs(score-sol["error"]) < 1.e-7
    for region in ("inner", "central"):
        for metric in ("raw", "unit"):
            for kind in ("balanced", "free"):
                sol = result[f"{region} {metric} 2 {kind}"]
                pred = predict(L, sol, average)
                print("holdout", region, metric, kind,
                      f"{errors(rows, pred, region, metric, True):.7g}")


def test(L, rows, average):
    rng = np.random.default_rng(130992)
    worst = 0.
    for n, name in [(2, "free"), (2, "balanced"), (2, "equal"), (1, "free")]:
        for region in ("all", "central", "inner"):
            task = Fit(L, rows, n, name, region, "unit", average)
            x = task.start(8)
            if name == "free":
                x[-n:] = np.linspace(-2.3, 2.21, n)
            v, D = task.evaluate(x)
            u = rng.normal(size=len(x))
            h = 1.e-6
            numerical = (task.evaluate(x+h*u)[0]-task.evaluate(x-h*u)[0])/(2*h)
            assert norm(numerical-D@u) < 1.e-7*norm(D@u)
            direct = transform(task.direct(x), task.weights, region)-task.target
            worst = max(worst, norm(v-direct.ravel())/norm(v))
    assert worst < 1.e-9
    print(L, "directional derivatives pass, largest interpolation check", f"{worst:.4g}")


if __name__ == "__main__":
    result = json.loads(Path("four_witnesses.json").read_text())
    for branch in BRANCHES:
        L, rows = archived(branch)
        print(branch)
        test(L, rows, False)
        check(L, rows, result[branch], False)
        for dest in BRANCHES:
            if dest == branch:
                continue
            new, measured = archived(dest)
            for metric in ("raw", "unit"):
                pred = predict(new, result[branch][f"all {metric} 2 balanced"], False)
                print("predict", dest, metric, f"{errors(measured, pred, 'all', metric):.7g}")
