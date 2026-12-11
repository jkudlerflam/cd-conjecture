"""Adversary: exact linear sensitivity of the HF residual shifts dk_a (method B, Wick self-energy) to the correlators.
dk is affine in C_r[p,q]; perturb each Re/Im entry by 1e-20 at dps 120 and report |d dk_a / d C| (max over a) and
the correlator error that would move max|dk| by 1%. Usage: python3 sens.py FERMI MODEL RESULT_JSON(with C, k)
"""
import sys, json
import mpmath as mp


def main(fermi, model, resf):
    mp.mp.dps = 120
    fd = json.load(open(fermi)); md = json.load(open(model)); R = json.load(open(resf))
    n = int(md["n"])
    T = mp.matrix([[mp.mpf(x) for x in r] for r in md["T_over_absT00_str"]])
    u = mp.mpf(10) ** (-int(fd["e"])); chi = mp.mpf(fd["chi_over_absT00"])
    M = mp.matrix(n, n)
    for i in range(n):
        M[i, i] = u
        if i + 1 < n:
            M[i, i + 1] = 1j * chi; M[i + 1, i] = -1j * chi
    h = lambda k: mp.expj(k) * T + M + mp.expj(-k) * T.T
    dh = lambda k: 1j * mp.expj(k) * T - 1j * mp.expj(-k) * T.T
    ks = [mp.mpf(x) for x in R["k"]]
    ps, vs = [], []
    for k in ks:
        E, Q = mp.eighe(h(k)); b = min(range(n), key=lambda i: abs(E[i]))
        p = Q[:, b]; ps.append(p); vs.append(mp.re((p.H * dh(k) * p)[0]))
    C = {int(r): mp.matrix([[mp.mpmathify(x) for x in row] for row in R["C"][r]]) for r in R["C"]}
    terms = [(S, Sp, mp.mpf(c)) for (S, Sp, c) in md["H4_normal_ordered_over_absT00_str"]]
    mo = lambda x: (0, x) if x < n else (1, x - n)

    def dk():
        corr = lambda A, B: C[B[0] - A[0]][A[1], B[1]]
        Sg = {r: mp.matrix(n, n) for r in (-1, 0, 1)}
        def add(cf, A, B):
            Sg[B[0] - A[0]][A[1], B[1]] += cf
        for Sx, Sp, c in terms:
            if len(Sx) == 1:
                add(c, mo(Sx[0]), mo(Sp[0]))
            elif len(Sx) == 2:
                A, B, Cc, D = mo(Sx[0]), mo(Sx[1]), mo(Sp[1]), mo(Sp[0])
                add(c * corr(A, D), B, Cc); add(c * corr(B, Cc), A, D)
                add(-c * corr(A, Cc), B, D); add(-c * corr(B, D), A, Cc)
        dE = [mp.re((p.H * (Sg[0] + Sg[1] * mp.expj(k) + Sg[-1] * mp.expj(-k)) * p)[0]) for k, p in zip(ks, ps)]
        w = [1 / abs(v) for v in vs]; dmu = sum(e * x for e, x in zip(dE, w)) / sum(w)
        return [-(e - dmu) / v for e, v in zip(dE, vs)]
    d0 = dk(); mx = max(abs(x) for x in d0); eps = mp.mpf(10) ** (-20); out = []
    for r in (-1, 0, 1):
        for p in range(n):
            for q in range(n):
                for ph in (1, 1j):
                    o = C[r][p, q]; C[r][p, q] = o + ph * eps
                    s = max(abs(a - b) for a, b in zip(dk(), d0)) / eps
                    C[r][p, q] = o
                    out.append((s, r, p, q, "re" if ph == 1 else "im"))
    out.sort(key=lambda x: -x[0])
    print(json.dumps(dict(source=resf, max_dk=mp.nstr(mx, 12),
                          top=[[mp.nstr(s, 4), r, p, q, ph, mp.nstr(mx / 100 / s, 3)] for s, r, p, q, ph in out[:12]],
                          note="last field: correlator error in that entry that moves max|dk| by 1%"), indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:4])
