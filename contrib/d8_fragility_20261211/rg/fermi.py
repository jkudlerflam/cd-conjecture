"""High-precision Fermi points, velocities and Bloch vectors of the certified members (exact T from
effective_d8/members.py) and of the vertices/ model files (T from the decimal strings).
Usage: python3 fermi.py NAME [NAME...]   NAME in wall3, wall6, wall10, coef2, wall2, chiral11, model:<file>
Writes fermi_<name>.json : k (float + 40-digit string), v, psi (complex list), pair-sum data."""
import json, sys, itertools
from pathlib import Path
import mpmath as mp
HERE = Path(__file__).resolve().parent
ED = HERE.parents[1] / "c_numerics_20261211" / "effective_d8"
sys.path.insert(0, str(ED))


def points(T, M, n, dps):
    mp.mp.dps = dps
    deg = 2 * n
    nodes = [mp.expj(2 * mp.pi * j / (deg + 1)) for j in range(deg + 1)]
    vals = [mp.det(z * z * T + z * M + T.T) for z in nodes]
    coeffs = [sum(vals[j] * nodes[j] ** (-p) for j in range(deg + 1)) / (deg + 1) for p in range(deg + 1)]
    roots = mp.polyroots(coeffs[::-1], maxsteps=4000, extraprec=dps)
    out = []
    for r in roots:
        if abs(abs(r) - 1) < mp.mpf(10) ** (-dps // 3):
            k = mp.arg(r)
            H = mp.expj(k) * T + M + T.T * mp.expj(-k)
            E, Q = mp.eighe(H)
            a = min(range(n), key=lambda i: abs(E[i]))
            psi = Q[:, a]
            dH = 1j * mp.expj(k) * T - 1j * mp.expj(-k) * T.T
            v = mp.re((psi.H * dH * psi)[0])
            # fix gauge: largest component real positive
            j = max(range(n), key=lambda i: abs(psi[i]))
            psi = psi * abs(psi[j]) / psi[j]
            out.append((k, v, psi))
    out.sort(key=lambda p: p[0])
    return out


def from_member(name):
    from members import wall, coefficient_n2, chiral
    from bands import mp_member
    if name.startswith("wall"):
        n = int(name[4:]); m = wall(n); dps = 60 + 8 * n * n
    elif name == "coef2":
        m = coefficient_n2(); dps = 80
    elif name == "chiral11":
        m = chiral(); dps = 700
    mp.mp.dps = dps
    T, M = mp_member(m)
    return T, M, m["n"], dps


def from_model(fname):
    d = json.load(open(fname))
    n = int(d["n"]); dps = 60 + 8 * n * n
    mp.mp.dps = dps
    T = mp.matrix([[mp.mpf(x) for x in row] for row in d["T_over_absT00_str"]])
    u = mp.mpf(str(d["u_over_absT00"])); chi = mp.mpf(str(d["chi_over_absT00"]))
    M = mp.matrix(n, n)
    for i in range(n):
        M[i, i] = u
        if i + 1 < n:
            M[i, i + 1] = 1j * chi; M[i + 1, i] = -1j * chi
    return T, M, n, dps


if __name__ == "__main__":
    for name in sys.argv[1:]:
        if name.startswith("model:"):
            T, M, n, dps = from_model(name[6:]); tag = Path(name[6:]).stem
        else:
            T, M, n, dps = from_member(name); tag = name
        pts = points(T, M, n, dps)
        ks = [p[0] for p in pts]
        P = len(ks)
        # pair-sum mismatches at full precision
        sums = [(i, j, ks[i] + ks[j]) for i, j in itertools.combinations_with_replacement(range(P), 2)]
        def ch(x):
            return abs(2 * mp.sin(x / 2))
        best = sorted(((ch(a[2] - b[2]), a[:2], b[:2]) for a, b in itertools.combinations(sums, 2)), key=lambda t: t[0])
        res = dict(name=tag, n=n, dps=dps, k=[float(k) for k in ks], k_str=[mp.nstr(k, 40) for k in ks],
                   v=[float(p[1]) for p in pts],
                   psi=[[[float(mp.re(x)), float(mp.im(x))] for x in p[2]] for p in pts],
                   smallest_pairsum_chords=[[mp.nstr(c, 8), list(a), list(b)] for c, a, b in best[:12]])
        json.dump(res, open(HERE / f"fermi_{tag}.json", "w"), indent=1)
        print(tag, P, "points; smallest chords", [x[0] for x in res["smallest_pairsum_chords"][:6]], flush=True)
