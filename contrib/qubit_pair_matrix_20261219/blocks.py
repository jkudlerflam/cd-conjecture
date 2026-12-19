"""Validate measured rows and compute raw staggered amplitude diagnostics."""
import json
from pathlib import Path
import sys

import numpy as np

from peaks import TAGS, WINDOWS, archived, matrix_rows

DATA = Path(__file__).parent / "data"
SETS = {"Q": [2, 3, 4, 5], "E": [0, 1], "T": [6, 7]}
# X'_P2, X'_P3, X'_R2, 2n, X'_b, Y'_P2, Y'_P3, Y'_R2, 0, Y'_b
K, B = [5, 1, 7], [0, 6]


def hermitian(x):
    c, a = x[..., 0], x[..., 1]
    xx = np.concatenate([(c+a).real, (c+a).imag], axis=-1)
    yy = np.concatenate([(a-c).imag, (c-a).real], axis=-1)
    return 2*np.concatenate([xx, yy], axis=-2)


def validate(tag, survey=None):
    with np.load(DATA / (tag+".npz"), allow_pickle=False) as z:
        meta = json.loads(str(z["extra"]))
        assert meta["tag"] == meta["run"]["tag"] == tag
        assert meta["probes"] == ["P2", "P3", "R2", "n", "b"]
        l = meta["run"]["L"]
        assert meta["stage"]["chi"] == {128: 1024, 256: 1536}[l]
        assert max(meta["entropy_err"], meta["correlation_err"]) < 1e-8
        assert np.isfinite(z["entropy"]).all()
        i, x, y = z["anchors"], z["connected"], z["means"]
        assert x.shape == (8, l-3, 5, 5, 2) and y.shape == (l-3, 5)
        np.testing.assert_array_equal(i, [l//8, l//8+1, *range(l//4, l//4+4),
                                          3*l//8, 3*l//8+1])
        assert np.isfinite(x).all() and np.isfinite(y).all()
        assert np.all(x[np.arange(l-3)[None, :] < i[:, None]+4] == 0)
        assert np.all(x[:, :, :4, 4] == 0) and np.all(x[:, :, 4, :4] == 0)
        assert np.all(y[:, 4] == 0)
        assert np.max(abs(hermitian(x)[..., 8, :])) < 1e-12
        assert np.max(abs(hermitian(x)[..., :, 8])) < 1e-12
        if survey:
            s, = [row for row in json.loads((survey/"sources.json").read_text())
                  if row["tag"] == tag]
            assert s["record_sha256"] == meta["record_sha256"]
            assert s["tensor_bytes"] == meta["bytes"] and s["run"] == meta["run"]
            for old, new in zip(archived(survey, tag), matrix_rows(DATA, tag), strict=True):
                assert old[:2] == new[:2]
                np.testing.assert_array_equal(old[2], new[2][:len(old[2])])
                for a, b in zip([old[3], *old[4]], [new[3], *new[4]], strict=True):
                    np.testing.assert_allclose(a, np.array(b)[..., :len(old[2])],
                                               rtol=0, atol=1e-10)
    return l, i, x


def windows(l, anchors, x):
    for label, group in SETS.items():
        i = anchors[group]
        for w, (lo, hi) in enumerate(WINDOWS, 1):
            r = np.arange(int(np.ceil(lo*l)), int(np.floor(hi*l))+1)
            assert min(r) >= 4 and max(i)+max(r) <= l-4
            rows = x[np.array(group)[:, None], i[:, None]+r]
            yield label+str(w), i, r, rows.mean(axis=0)


def block(m, idx):
    return m[..., idx, :][..., idx]


def ratios(m):
    a, b = block(m, K), block(m, B)
    sk, sb = [np.linalg.svd(t, compute_uv=False) for t in (a, b)]
    return (sk[1]/sk[0], sb[1]/sb[0], a[0, 1]/a[0, 0], a[0, 2]/a[0, 0],
            a[1, 0]/a[0, 0], a[2, 0]/a[0, 0], b[0, 1]/b[0, 0], b[1, 0]/b[0, 0])


def main(survey=None):
    for tag in TAGS:
        if not (DATA / (tag+".npz")).exists():
            print("No matrix for", tag)
            continue
        l, i, x = validate(tag, survey)
        full = hermitian(x)
        cross = max(np.max(abs(full[..., j, k])) for j in K for k in B+[2, 3])
        cross = max(cross, max(np.max(abs(full[..., k, j])) for j in K for k in B+[2, 3]))
        print(tag, "max K cross", f"{cross:.4g}")
        if tag.startswith("four"):
            assert cross < 1e-6
        print("row   K2/K1  B2/B1  X3r   YRr   X3l   YRl   Y3r   Y3l")
        for name, _, r, y in windows(l, i, x):
            m = np.einsum("r,rij->ij", (-1.)**r, hermitian(y))/len(r)
            print(name, *(f"{v:+.5f}" for v in ratios(m)))


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) == 2 else None)
