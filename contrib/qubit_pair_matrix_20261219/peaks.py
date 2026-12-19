"""Frequency diagnostics on archived rows, or on the remeasured matrix."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import minimize_scalar

TAGS = ["four_L128_P0_rand7000", "four_L256_P1_rand7101", "four_L256_P0_rand7100",
        "p153c_L128_P0_rand1540", "p153c_L256_P1_rand1561"]
WINDOWS = [(0.10, 0.30), (0.15, 0.38)]


def peaks(y, n=1):
    """Localize maxima of |sum y_r exp(-i k r)|. Return cycles in units of pi."""
    r = np.arange(len(y))
    size = 32768
    q = 2 * np.fft.fftfreq(size)
    score = abs(np.fft.fft(y, size))
    ret = []
    for _ in range(n):
        k = q[np.argmax(score)]
        f = lambda x: -abs(np.exp(-1j * np.pi * x * r) @ y)
        res = minimize_scalar(f, bounds=(k-3/size, k+3/size), method="bounded",
                              options={"xatol": 1e-13})
        center = (res.x + 1) % 2 - 1
        if abs(abs(center)-1) < 1e-7:
            center = -1.
        ret.append((float(center), float(-res.fun / len(y))))
        score[abs((q - k + 1) % 2 - 1) < .6/np.pi] = 0
    return ret


def read(old, field):
    return np.array(old[field+"_re"]) + 1j*np.array(old[field+"_im"])


def archived(source, tag):
    l = int(tag.split("_L")[1].split("_")[0])
    d = json.loads((source / (tag+".json")).read_text())
    for i in (l//4, l//8):
        row = d["ref"+str(i)]
        j = np.array(row["j"])
        raw = []
        for dist in (2, 3):
            mean = read(d, "P1pt_sep"+str(dist))
            c = read(row, "pair"+str(dist)) - mean[i].conjugate() * mean[j]
            a = read(row, "quart"+str(dist)) - mean[i] * mean[j]
            raw.append((c, a))
        yield l, i, j-i, read(row, "G1"), raw


def matrix_rows(source, tag):
    with np.load(source / (tag+".npz"), allow_pickle=False) as z:
        x = z["connected"]
        l = len(z["means"])+3
        anchors = list(z["anchors"])
        for i in (l//4, l//8):
            a = x[anchors.index(i), i+4:l-4]
            yield l, i, np.arange(4, l-4-i), a[:, 4, 4, 0], [
                (a[:, d, d, 0], a[:, d, d, 1]) for d in (0, 1)]


def table(source, loader):
    print("tag anchor window     b1        b2     b1+b2    P2        P3      X2/Y2    X3/Y3")
    for tag in TAGS:
        for l, i, r, one, pairs in loader(source, tag):
            for w, (lo, hi) in enumerate(WINDOWS):
                take = (r >= lo*l) & (r <= hi*l)
                q1, q2 = sorted(k for k, _ in peaks(one[take], 2))
                qs, ratios = [], []
                for normal, anom in pairs:
                    qs.append(peaks(normal[take])[0][0])
                    x = np.mean((-1.)**r[take] * (normal + anom)[take].real)
                    y = np.mean((-1.)**r[take] * (normal - anom)[take].real)
                    ratios.append(x/y)
                line = [q1, q2, q1+q2, *qs]
                print(tag, f"{i:2d}", w+1, " ".join(f"{v:+.6f}" for v in line),
                      " ".join(f"{ratio:.4f}" for ratio in ratios))


if __name__ == "__main__":
    table(Path(sys.argv[1]), archived if len(sys.argv) == 2 else matrix_rows)
