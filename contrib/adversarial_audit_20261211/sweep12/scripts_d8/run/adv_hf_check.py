"""Adversary round 2: independent first-order HF Fermi-point shift (per t^2) from the t^14 junction H4.

Usage: python3 adv_hf_check.py FERMI_JSON MODEL_JSON [nodes_per_panel] [panels_per_interval]
Independent of velocity_scaling/hf_shift.py: own Fermi points (findroot on det h(k)), own eigenvectors and
Hellmann-Feynman velocities, correlators by Gauss-Legendre on the intervals between Fermi points (not midpoint),
and quasiparticle energies as the directional derivative of the Wick energy <H4>(Gamma) of one junction
(central difference, exact for a quadratic) instead of an explicit self-energy. Single mu from sum_a dk_a s_a = 0.
"""
import sys, json
import mpmath as mp


PANELS = 1


def main(fermi, model, nodes=120):
    fd = json.load(open(fermi)); md = json.load(open(model))
    n = int(md["n"]); mp.mp.dps = 40 + 6 * n
    T = mp.matrix([[mp.mpf(x) for x in r] for r in md["T_over_absT00_str"]])
    u = mp.mpf(10) ** (-int(fd["e"])); chi = mp.mpf(fd["chi_over_absT00"])
    M = mp.matrix(n, n)
    for i in range(n):
        M[i, i] = u
        if i + 1 < n:
            M[i, i + 1] = 1j * chi; M[i + 1, i] = -1j * chi
    h = lambda k: mp.expj(k) * T + M + mp.expj(-k) * T.T
    dh = lambda k: 1j * mp.expj(k) * T - 1j * mp.expj(-k) * T.T
    # Fermi points: refine file guesses with findroot on the eigenvalue closest to 0
    def e0(k):
        E = mp.eighe(h(k))[0]
        return min((E[i] for i in range(n)), key=abs)
    ks = [mp.findroot(e0, mp.mpf(k0)) for k0 in fd["k_str"]]
    ks.sort()
    psis, vs = [], []
    for k in ks:
        E, Q = mp.eighe(h(k)); b = min(range(n), key=lambda i: abs(E[i]))
        p = Q[:, b]; psis.append(p); vs.append(mp.re((p.H * dh(k) * p)[0]))
    # correlators C[r][p,q] = <c^dag_{x,p} c_{x+r,q}> = int dk/2pi e^{ikr} sum_{occ b} Q_qb conj(Q_pb)
    # breakpoints: Fermi points, plus the avoided crossings of the wide orbital-0 band (|k| = pi/2), plus panels
    # all bands ~ -2 T_jj cos k vanish at |k| = pi/2: nested avoided crossings of widths ~ |T_jj|, refine geometrically
    geo = [s * mp.pi / 2 + d * mp.mpf(10) ** (-m / mp.mpf(2)) for s in (-1, 1) for d in (-1, 1) for m in range(1, 9 * n + 4)]
    base = sorted(set([-mp.pi, mp.pi, -mp.pi / 2, mp.pi / 2] + ks + [g for g in geo if abs(g) < mp.pi]))
    br = []
    for a, b in zip(base[:-1], base[1:]):
        br += [a + (b - a) * j / PANELS for j in range(PANELS)]
    br.append(base[-1])
    xs, ws = zip(*[(x, w) for x, w in zip(*gl(nodes))])
    C = {r: mp.matrix(n, n) for r in (-1, 0, 1)}
    for a, b in zip(br[:-1], br[1:]):
        for x, w in zip(xs, ws):
            k = (a + b) / 2 + (b - a) / 2 * x; ww = w * (b - a) / 2 / (2 * mp.pi)
            E, Q = mp.eighe(h(k))
            for bb in range(n):
                if E[bb] < 0:
                    for p in range(n):
                        for q in range(n):
                            val = Q[q, bb] * mp.conj(Q[p, bb]) * ww
                            for r in (-1, 0, 1):
                                C[r][p, q] += mp.expj(k * r) * val
    terms = [(S, Sp, mp.mpf(c)) for (S, Sp, c) in md["H4_normal_ordered_over_absT00_str"]]
    mode = lambda m: (0, m) if m < n else (1, m - n)
    def energy(G):  # <H4> per junction, G[X][Y] = <c^dag_X c_Y>, X,Y mode indices 0..2n-1
        s = 0
        for S, Sp, c in terms:
            if len(S) == 1:
                s += c * G[S[0]][Sp[0]]
            elif len(S) == 2:
                s += c * (G[S[0]][Sp[0]] * G[S[1]][Sp[1]] - G[S[0]][Sp[1]] * G[S[1]][Sp[0]])
        return s
    G0 = [[C[mode(Y)[0] - mode(X)[0]][mode(X)[1], mode(Y)[1]] for Y in range(2 * n)] for X in range(2 * n)]
    eps = mp.mpf(10) ** (-15)
    dE = []
    for k, p in zip(ks, psis):
        phi = [mp.expj(k * mode(X)[0]) * p[mode(X)[1]] for X in range(2 * n)]
        D = [[mp.conj(phi[X]) * phi[Y] for Y in range(2 * n)] for X in range(2 * n)]
        Gp = [[G0[X][Y] + eps * D[X][Y] for Y in range(2 * n)] for X in range(2 * n)]
        Gm = [[G0[X][Y] - eps * D[X][Y] for Y in range(2 * n)] for X in range(2 * n)]
        dE.append(mp.re((energy(Gp) - energy(Gm)) / (2 * eps)))
    w = [1 / abs(v) for v in vs]
    dmu = sum(e * x for e, x in zip(dE, w)) / sum(w)
    dk = [-(e - dmu) / v for e, v in zip(dE, vs)]   # crossing moves by -(dE-dmu)/v
    P = len(ks)
    quads = [(abs(2 * mp.asin(mp.sin((ks[a] + ks[b] - ks[c] - ks[d]) / 2))), (a, b, c, d)) for a in range(P) for b in range(a + 1, P)
             for c in range(P) for d in range(c + 1, P) if {a, b} != {c, d}]
    q, (a, b, c, d) = min(quads, key=lambda z: z[0])
    shift = dk[a] + dk[b] - dk[c] - dk[d]
    mx = max(abs(x) for x in dk)
    out = dict(n=n, nodes=nodes, k=[mp.nstr(x, 12) for x in ks], v=[mp.nstr(x, 8) for x in vs], occ=[mp.nstr(mp.re(C[0][i, i]), 10) for i in range(n)],
               dE=[mp.nstr(x, 8) for x in dE], dmu=mp.nstr(dmu, 8), dk_res=[mp.nstr(x, 8) for x in dk], q4_min=mp.nstr(q, 8),
               max_dk_over_q=mp.nstr(mx / q, 6), t_HF=mp.nstr(mp.sqrt(q / 4 / mx), 6),
               min_quad=(a, b, c, d), mismatch_shift_per_t2=mp.nstr(shift, 8), t_resonance=mp.nstr(mp.sqrt(q / abs(shift)), 6))
    print(json.dumps(out, indent=1))


def gl(m):
    xs, ws = [], []
    for i in range(1, m + 1):
        x = mp.cos(mp.pi * (i - mp.mpf(1) / 4) / (m + mp.mpf(1) / 2))
        for _ in range(100):
            p0, p1 = mp.mpf(1), x
            for j in range(2, m + 1):
                p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
            dp = m * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp; x -= dx
            if abs(dx) < mp.mpf(10) ** (-mp.mp.dps + 5):
                break
        xs.append(x); ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws


if __name__ == "__main__":
    a = sys.argv[1:]
    if len(a) > 3:
        PANELS = int(a[3])
    main(a[0], a[1], int(a[2]) if len(a) > 2 else 120)
