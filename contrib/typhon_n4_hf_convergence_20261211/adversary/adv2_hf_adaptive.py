"""Adversary (Typhon HF convergence): independent ADAPTIVE recomputation of the n=4 e=14 first-order HF shift.

Usage: python3 adv2_hf_adaptive.py FERMI_JSON MODEL_JSON MODE DPS GLNODES LOG10TOL NUNIF SHIFT
MODE = blind : initial cuts = Fermi points (own findroot on det h), -pi, pi, plus NUNIF uniform cuts shifted by SHIFT*2pi/NUNIF;
               NO +-pi/2 and NO geometric set -- the bisection must find every feature itself.
MODE = roots : blind cuts + every zero of det h(z) (degree-2n polynomial in z = e^{ik}; this is the complete list of
               points where the occupied projector is non-analytic) with geometric offsets |kappa| * 10^(j/2) around Re k.
Each panel: GL-m on [a,b] vs GL-m on both halves; accept halves if max |diff| over all 48 correlator entries
< 10^LOG10TOL * (b-a)/(2pi), else bisect. Then quasiparticle shifts two ways: (A) directional derivative of the Wick
energy (as adv_hf_check.py) and (B) explicit Wick self-energy Sigma(k) (as hf_shift.py), each with own high-precision
eigenvectors/velocities and also with the float psi/v stored in the Fermi file (to isolate hf_shift.py input error).
"""
import sys, json, time
import mpmath as mp


def gl(m):
    xs, ws = [], []
    for i in range(1, m + 1):
        x = mp.cos(mp.pi * (i - mp.mpf(1) / 4) / (m + mp.mpf(1) / 2))
        for _ in range(200):
            p0, p1 = mp.mpf(1), x
            for j in range(2, m + 1):
                p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
            dp = m * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp; x -= dx
            if abs(dx) < mp.mpf(10) ** (-mp.mp.dps + 5):
                break
        xs.append(x); ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws


def main(fermi, model, mode, dps, m, ltol, nunif, shift):
    t0 = time.time()
    fd = json.load(open(fermi)); md = json.load(open(model))
    n = int(md["n"]); mp.mp.dps = dps
    T = mp.matrix([[mp.mpf(x) for x in r] for r in md["T_over_absT00_str"]])
    u = mp.mpf(10) ** (-int(fd["e"])); chi = mp.mpf(fd["chi_over_absT00"])
    M = mp.matrix(n, n)
    for i in range(n):
        M[i, i] = u
        if i + 1 < n:
            M[i, i + 1] = 1j * chi; M[i + 1, i] = -1j * chi
    h = lambda k: mp.expj(k) * T + M + mp.expj(-k) * T.T
    dh = lambda k: 1j * mp.expj(k) * T - 1j * mp.expj(-k) * T.T
    detk = lambda k: mp.re(mp.det(h(k)))
    # det roots (complete feature list)
    deg = 2 * n; Np = 4 * deg
    with mp.workdps(2 * dps):
        pts = [mp.expj(2 * mp.pi * j / Np) for j in range(Np)]
        vals = [mp.det(z * z * T + z * M + T.T) for z in pts]
        coef = [sum(vals[j] * mp.expj(-2 * mp.pi * j * q / Np) for j in range(Np)) / Np for q in range(deg + 1)]
        roots = mp.polyroots(coef[::-1], maxsteps=4000, extraprec=8 * dps)
    feats = sorted([(mp.arg(z), mp.log(abs(z))) for z in roots], key=lambda x: x[0])
    # Fermi points: own refinement on det h (sign change), seeds from the unit-circle roots
    ks = sorted(mp.findroot(detk, th) for th, ka in feats if abs(ka) < mp.mpf(10) ** (-dps // 3))
    cuts = set([-mp.pi, mp.pi] + ks)
    for j in range(nunif):
        c = -mp.pi + 2 * mp.pi * (j + mp.mpf(shift)) / nunif
        if -mp.pi < c < mp.pi:
            cuts.add(c)
    if mode == "roots":
        for th, ka in feats:
            if abs(ka) < mp.mpf(10) ** (-dps // 3):
                continue
            cuts.add(th)
            for j in range(0, 80):
                for s in (-1, 1):
                    c = th + s * abs(ka) * mp.mpf(10) ** (mp.mpf(j) / 2)
                    if -mp.pi < c < mp.pi and abs(c - th) < 1:
                        cuts.add(c)
    cuts = sorted(cuts)
    xs, ws = gl(m)
    nev = [0]

    def f(k):
        nev[0] += 1
        E, Q = mp.eighe(h(k))
        P = mp.matrix(n, n)
        for b in range(n):
            if E[b] < 0:
                for p in range(n):
                    for q in range(n):
                        P[p, q] += Q[q, b] * mp.conj(Q[p, b])
        out = []
        for r in (-1, 0, 1):
            e = mp.expj(k * r)
            out += [e * P[p, q] for p in range(n) for q in range(n)]
        return out

    def glp(a, b):
        s = [mp.mpc(0)] * (3 * n * n)
        for x, w in zip(xs, ws):
            v = f((a + b) / 2 + (b - a) / 2 * x)
            ww = w * (b - a) / 2
            s = [si + ww * vi for si, vi in zip(s, v)]
        return s

    tol = mp.mpf(10) ** ltol
    total = [mp.mpc(0)] * (3 * n * n)
    npan = [0]; mindw = [mp.mpf(10)]; maxdepth = [0]
    for a0, b0 in zip(cuts[:-1], cuts[1:]):
        stack = [(a0, b0, glp(a0, b0), 0)]
        while stack:
            a, b, I1, d = stack.pop()
            c = (a + b) / 2
            L, R = glp(a, c), glp(c, b)
            I2 = [x + y for x, y in zip(L, R)]
            err = max(abs(x - y) for x, y in zip(I1, I2))
            if err < tol * (b - a) / (2 * mp.pi) or d > 400 or (b - a) < mp.mpf(10) ** (-dps + 10):
                total = [t + x for t, x in zip(total, I2)]
                npan[0] += 1; mindw[0] = min(mindw[0], b - a); maxdepth[0] = max(maxdepth[0], d)
            else:
                stack.append((a, c, L, d + 1)); stack.append((c, b, R, d + 1))
    total = [t / (2 * mp.pi) for t in total]
    C = {}
    for i, r in enumerate((-1, 0, 1)):
        C[r] = mp.matrix(n, n)
        for p in range(n):
            for q in range(n):
                C[r][p, q] = total[i * n * n + p * n + q]
    # quasiparticle shifts
    terms = [(S, Sp, mp.mpf(c)) for (S, Sp, c) in md["H4_normal_ordered_over_absT00_str"]]
    mo = lambda x: (0, x) if x < n else (1, x - n)
    corr = lambda A, B: C[B[0] - A[0]][A[1], B[1]]
    G0 = [[corr(mo(X), mo(Y)) for Y in range(2 * n)] for X in range(2 * n)]

    def energy(G):
        s = 0
        for S, Sp, c in terms:
            if len(S) == 1:
                s += c * G[S[0]][Sp[0]]
            elif len(S) == 2:
                s += c * (G[S[0]][Sp[0]] * G[S[1]][Sp[1]] - G[S[0]][Sp[1]] * G[S[1]][Sp[0]])
        return s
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
    own_psi, own_v = [], []
    for k in ks:
        E, Q = mp.eighe(h(k)); b = min(range(n), key=lambda i: abs(E[i]))
        p = Q[:, b]; own_psi.append(p); own_v.append(mp.re((p.H * dh(k) * p)[0]))
    file_psi = [mp.matrix([mp.mpc(*z) for z in p]) for p in fd["psi"]]
    file_v = [mp.mpf(x) for x in fd["v"]]
    file_k = sorted(mp.mpf(x) for x in fd["k_str"])
    P = len(ks)
    q4, quad = min(((abs(2 * mp.asin(mp.sin((ks[a] + ks[b] - ks[c] - ks[d]) / 2))), (a, b, c, d)) for a in range(P) for b in range(a + 1, P)
                    for c in range(P) for d in range(c + 1, P) if {a, b} != {c, d}), key=lambda z: z[0])

    def shifts(psis, vs, kk, how):
        dE = []
        for k, p in zip(kk, psis):
            if how == "A":
                eps = mp.mpf(10) ** (-15)
                phi = [mp.expj(k * mo(X)[0]) * p[mo(X)[1]] for X in range(2 * n)]
                Gp = [[G0[X][Y] + eps * mp.conj(phi[X]) * phi[Y] for Y in range(2 * n)] for X in range(2 * n)]
                Gm = [[G0[X][Y] - eps * mp.conj(phi[X]) * phi[Y] for Y in range(2 * n)] for X in range(2 * n)]
                dE.append(mp.re((energy(Gp) - energy(Gm)) / (2 * eps)))
            else:
                Sk = Sg[0] + Sg[1] * mp.expj(k) + Sg[-1] * mp.expj(-k)
                dE.append(mp.re((p.H * Sk * p)[0]))
        w = [1 / abs(v) for v in vs]
        dmu = sum(e * x for e, x in zip(dE, w)) / sum(w)
        dk = [-(e - dmu) / v for e, v in zip(dE, vs)]
        a, b, c, d = quad
        sh = dk[a] + dk[b] - dk[c] - dk[d]; mx = max(abs(x) for x in dk)
        return dict(dE=[mp.nstr(x, 12) for x in dE], dmu=mp.nstr(dmu, 12), dk_res=[mp.nstr(x, 12) for x in dk],
                    max_dk_over_q=mp.nstr(mx / q4, 10), t_HF=mp.nstr(mp.sqrt(q4 / 4 / mx), 10),
                    mismatch_shift_per_t2=mp.nstr(sh, 10), t_resonance=mp.nstr(mp.sqrt(q4 / abs(sh)), 10))
    # sensitivity: dk is affine in the correlators; d(max-component dk)/d(Re,Im C_r[p,q]) by exact linearity (unit perturbation)
    base_sh = shifts(own_psi, own_v, ks, "B"); ia = max(range(P), key=lambda i: abs(mp.mpf(base_sh["dk_res"][i])))
    def dk_of():
        for r in (-1, 0, 1):
            Sg[r] = mp.matrix(n, n)
        for Sx, Sp, c in terms:
            if len(Sx) == 1:
                add(c, mo(Sx[0]), mo(Sp[0]))
            elif len(Sx) == 2:
                A, B, Cc, D = mo(Sx[0]), mo(Sx[1]), mo(Sp[1]), mo(Sp[0])
                add(c * corr(A, D), B, Cc); add(c * corr(B, Cc), A, D)
                add(-c * corr(A, Cc), B, D); add(-c * corr(B, D), A, Cc)
        return mp.mpf(shifts(own_psi, own_v, ks, "B")["dk_res"][ia])
    d0 = dk_of(); sens = []
    for r in (-1, 0, 1):
        for p_ in range(n):
            for q_ in range(n):
                for ph in (1, 1j):
                    old_ = C[r][p_, q_]; C[r][p_, q_] = old_ + ph * mp.mpf(10) ** (-30)
                    sens.append((abs(dk_of() - d0) * mp.mpf(10) ** 30, r, p_, q_, "re" if ph == 1 else "im"))
                    C[r][p_, q_] = old_
    dk_of()
    sens.sort(key=lambda x: -x[0])
    res = dict(mode=mode, dps=dps, gl_nodes=m, log10tol=ltol, nunif=nunif, shift=shift,
               det_roots=[dict(theta=mp.nstr(th, 20), kappa=mp.nstr(ka, 8)) for th, ka in feats],
               k=[mp.nstr(x, 30) for x in ks], k_minus_file=[mp.nstr(x - y, 5) for x, y in zip(ks, file_k)],
               v=[mp.nstr(x, 12) for x in own_v], q4_min=mp.nstr(q4, 12), min_quad=quad,
               n_cuts=len(cuts), n_panels=npan[0], min_panel_width=mp.nstr(mindw[0], 5), max_depth=maxdepth[0], n_evals=nev[0],
               occ=[mp.nstr(mp.re(C[0][i, i]), 40) for i in range(n)],
               C={str(r): [[mp.nstr(C[r][p, q], 45) for q in range(n)] for p in range(n)] for r in (-1, 0, 1)},
               own_A=shifts(own_psi, own_v, ks, "A"), own_B=shifts(own_psi, own_v, ks, "B"),
               filepsi_B=shifts(file_psi, file_v, file_k, "B"), filepsi_A=shifts(file_psi, file_v, file_k, "A"),
               sensitivity_top=[[mp.nstr(x[0], 4), x[1], x[2], x[3], x[4]] for x in sens[:8]], sensitivity_component=ia,
               seconds=time.time() - t0)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    a = sys.argv[1:]
    main(a[0], a[1], a[2], int(a[3]), int(a[4]), int(a[5]), int(a[6]), a[7])
