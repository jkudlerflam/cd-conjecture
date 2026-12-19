"""Test the strip Ward relation on all endpoint and energy filters."""
import json
from pathlib import Path
import sys
import numpy as np
from fit import ROOT, shapes, weight, validate, norm, NAMES


def coeff(radius):
    inds = np.arange(-radius, radius+1)
    powers = np.arange(len(inds))
    return inds, np.linalg.solve(inds[None, :].astype(float)**powers[:, None], powers == 1)


def u_fields(L, bonds):
    k = np.pi/L
    z = np.arange(L)+.5
    t = [k*(z[None, :]+s*(bonds[:, None]+1))/2 for s in (-1, 1)]
    u = sum(k/2/np.tan(a) for a in t)
    grad = -sum((k/2/np.sin(a))**2 for a in t)
    return u, grad


def load(vertex):
    L, bonds, c, v = validate(vertex)
    path = vertex.with_name(vertex.name.replace("_vertex", "_ward"))
    with np.load(vertex) as raw, np.load(path) as aux:
        old, new = (json.loads(str(f['extra'])) for f in (raw, aux))
        for k in ("source_sha256", "record_sha256", "run", "tag", "probes"):
            assert old[k] == new[k]
        assert max(new['entropy_err'], new['internal_err']) < 1e-8
        assert np.array_equal(raw["W"], aux["W"])
        W, l, r = (aux[k] for k in ("W", "left", "right"))
        assert l.shape == r.shape == (L, 12, 4)
        def both(w, x):
            return np.einsum('ij,jab->aib', w, x).reshape(12, 12)
        err = max(*(np.max(abs(raw[k]-aux[k])) for k in ("a", "b")),
                  np.max(abs(both(W, l).T-c)), np.max(abs(both(W[:, ::-1], r)-c)))
        assert err < 1e-8
        print("Ward consistency", err, "checks", new["entropy_err"], new["internal_err"])
    return L, bonds, v, l, r


def parts(L, bonds, v, l, r, radius, separate=False):
    W = weight(L)[2]
    _, _, p, _, filt = shapes(L, bonds)
    p = np.tensordot(filt, p, axes=1)
    u, grad = [filt@x for x in u_fields(L, bonds)]
    G = (2*np.pi*np.tensordot(filt, v, axes=1)).reshape(3, 3, 4, 3, 4).transpose(0, 1, 3, 2, 4)

    def one(w, x):
        der = sum(a*np.roll(x, -j, axis=0) for j, a in zip(*coeff(radius)))
        def combine(f, data):
            return np.einsum('kj,ij,jab->kaib', f, w, data).reshape(3, 3, 4, 3, 4)
        return combine(u, der), combine(grad, x)

    dr, br = [a.transpose(0, 1, 3, 2, 4) for a in one(W[:, ::-1], r)]
    dl, bl = [b.transpose(0, 3, 1, 4, 2) for b in one(W, l)]
    if separate:
        return G, dl+dr, bl, br, p
    return G, dl+dr, bl+br, p


def stats(obs, d, b):
    denom = d+b
    ratios = obs/denom
    speed = denom@obs/(denom@denom)
    original = norm(obs-speed*denom)/norm(obs)
    design = np.column_stack([d, b])
    v, w = np.linalg.lstsq(design, obs, rcond=None)[0]
    return [np.min(ratios), np.median(ratios), np.max(ratios), speed, original,
            np.linalg.cond(design), v, w/v, norm(obs-design@[v, w])/norm(obs)]


def run(path):
    args = load(path)
    print("radius probe min median max fixed_speed fixed_err cond free_speed dimension free_err")
    for rad in (1, 2, 3):
        G, D, B, p = parts(*args, rad)
        for j, name in enumerate(NAMES[:4]):
            y, d, b = [(x[:, :, :, j, j]/p).ravel() for x in (G, D, B)]
            print(rad, name, *(f"{x:.6g}" for x in stats(y, d, b)))
    ratio = np.diagonal(G, axis1=-2, axis2=-1)/np.diagonal(D+B, axis1=-2, axis2=-1)
    print("x y z n D1 K1 D2 speed_ratio_K1/n")
    for a, i, j in np.ndindex(3, 3, 3):
        x = ratio[a, i, j]
        print(i+2, a+15, 14-j, *(f"{q:.7g}" for q in [*x, x[2]/x[0]]))


if __name__ == "__main__":
    for name in sys.argv[1:]:
        run(Path(name))
