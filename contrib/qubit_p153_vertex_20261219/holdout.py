"""Predict one whole vertex using only the other and the covariance."""
from itertools import product
import json
from pathlib import Path
import numpy as np
from numpy.linalg import norm

from folded import normalize, pair
from reference import BRANCHES, archived
from solve import Fit
from validate_solution import predict


class TwoChannel(Fit):
    def __init__(self, L, C, vertex, keep, metric, average, variant="balanced"):
        assert keep in (1, 2)
        rows = [C, np.ones_like(vertex), np.ones_like(vertex)]
        rows[keep] = vertex
        super().__init__(L, rows, 2, variant, "all", metric, average)
        # The omitted array has never been supplied to this object.
        mask = self.degree != 3-keep
        self.mask = mask
        self.target = self.target[mask]
        self.degree = self.degree[mask]
        self.relative = self.relative[mask]


class VertexOnly(Fit):
    def __init__(self, L, energy, flux, average):
        # Placeholder from H only, used for the eigenspace initializer.
        D, E, _ = pair(L, 0., average)
        fake = D[:, 0]@np.linalg.lstsq(E[:, 0], energy.reshape(27, 16), rcond=None)[0]
        fake = fake.reshape(9, 4, 4)/(.02 if average else .18)
        rows = [fake, energy, flux]
        self.initial = Fit(L, rows, 2, "balanced", "all", "raw", average)
        super().__init__(L, rows, 2, "balanced", "all", "raw", average)
        self.mask = self.degree != 0
        self.target = self.target[self.mask]
        self.degree = self.degree[self.mask]
        self.relative = self.relative[self.mask]

    def start(self, seed):
        return self.initial.start(seed)


def choices(L, sol, average, keep):
    out = []
    pred = predict(L, sol, average)
    for signs in product((False, True), repeat=2):
        F = np.array(sol["F"])
        for i, flip in enumerate(signs):
            if flip:
                F[i] = F[i, :, ::-1].copy()
        alt = predict(L, dict(sol, F=F), average)
        for index in (0, keep):
            np.testing.assert_allclose(pred[index], alt[index], rtol=1.e-11, atol=1.e-12)
        out.append(alt[3-keep])
        if keep == 2:
            break
    return np.stack(out)


def evaluate(L, rows, sol, average, keep, metric):
    i = 3-keep
    pred = choices(L, sol, average, keep)
    scale = normalize(rows, "all", metric)[i]
    diff = (pred-rows[i])*scale
    errors = norm(diff.reshape(len(pred), -1), axis=1)
    print(metric, "predict", "flux" if i == 2 else "energy",
          f"training {sol['error']:.7f}", "speeds",
          *(f"{q[0]:.7g}" for q in sol["speeds"]),
          "prediction", *(f"{x:.7g}" for x in sorted(errors)))
    if i == 2:
        # Choose the discrete orientations on just the central 4x4
        # matrix of the three by three by three array.
        ix = 13
        choice = np.argmin(norm(diff[:, ix], axis=(1, 2)))
        mask = np.arange(27) != ix
        err = norm(diff[choice, mask])/norm(rows[i][mask]*scale)
        print("one matrix calibration", f"{err:.7g}")
    return errors


def summary(L, rows, average=True, stored=None):
    out = {}
    for metric in ("raw", "unit"):
        for keep in (1, 2):
            name = f"{metric} keep {keep}"
            task = TwoChannel(L, rows[0], rows[keep], keep, metric, average)
            if stored is None:
                sol = task.solution()
            else:
                sol = stored[name]
            pred = predict(L, sol, average)
            loss = sum(norm((pred[i]-rows[i])*task.weights[i])**2 for i in (0, keep))
            assert abs(np.sqrt(loss/2)-sol["error"]) < 1.e-11
            evaluate(L, rows, sol, average, keep, metric)
            out[name] = sol
    task = VertexOnly(L, *rows[1:], average)
    key = "raw vertices"
    sol = task.solution() if stored is None else stored[key]
    pred = predict(L, sol, average)
    loss = sum((norm(pred[i]-rows[i])/norm(rows[i]))**2 for i in (1, 2))
    assert abs(np.sqrt(loss/2)-sol["error"]) < 1.e-11
    err = norm(pred[0]-rows[0])/norm(rows[0])
    print("raw predict C", f"training {sol['error']:.7f}", "speeds",
          *(f"{q[0]:.7g}" for q in sol["speeds"]), "prediction", f"{err:.7g}")
    out[key] = sol
    return out


if __name__ == "__main__":
    results = {}
    for name in BRANCHES:
        print(name)
        results[name] = summary(*archived(name), average=False)
    Path("holdout.json").write_text(json.dumps(results, indent=2)+"\n")
