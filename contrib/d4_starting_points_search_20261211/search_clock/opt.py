"""Random-structured search + simple evolutionary optimizer maximising a robust finite-size c.

python opt.py CLASS SEED NSAMPLE NSTEP  -> data/opt_CLASS_SEED.jsonl

Classes (real = time-reversal symmetric bonds, normalised to Frobenius norm 4):
  u1u1   : real symmetric bond conserving n_A and n_B separately (site = qubit pair A,B, index 2a_A+a_B)
  z4     : real symmetric bond commuting with tau x tau (Z4 clock shift), i.e. Z4-symmetric
  real   : any real symmetric bond (no symmetry)
Starting points: random, or perturbations of a seed bond (two XX legs c=2, 4-state Potts c=1, two Ising c=1).

Robust score (designed to punish the usual finite-size fakes):
  c_cas(6,8), c_ent(8) (ring entanglement), v(6), v(8).
  score = min(c_cas, c_ent) if  unique ground state at both L, v8 > 0.05, 0.8 < v8/v6 < 1.25 (linear dispersion),
          |c_cas - c_ent| < 0.35 (consistency); otherwise score = min(c_cas, c_ent) - 2 (rejected).
"""
import sys, json, time
from clib import *
from families import su4_xxz

QAB = np.array([[q >> 1, q & 1] for q in range(4)])   # (n_A, n_B) per local state


def proj_u1u1(h):
    m = np.zeros_like(h)
    for i in range(16):
        for j in range(16):
            qi = QAB[i // 4] + QAB[i % 4]; qj = QAB[j // 4] + QAB[j % 4]
            if (qi == qj).all():
                m[i, j] = h[i, j]
    return m


T2 = np.kron(TAU, TAU)


def proj_z4(h):
    return sum(np.linalg.matrix_power(T2, m) @ h @ np.linalg.matrix_power(T2, 4 - m) for m in range(4)) / 4


PROJ = dict(u1u1=proj_u1u1, z4=proj_z4, real=lambda h: h)


def normalise(h):
    h = herm(h)
    h = h - np.trace(h) / 16 * np.eye(16)
    return 4 * h / np.linalg.norm(h)


def rand_bond(cls, rng):
    M = rng.normal(size=(16, 16)); M = M + M.T
    return normalise(PROJ[cls](M.astype(complex)))


def seeds(cls):
    s = {}
    if cls in ('u1u1', 'real'):
        s['two_xx'] = ladder_bond(xxz(2, 0), xxz(2, 0))
        s['su4'] = su4_swap()
    if cls in ('z4', 'real'):
        s['potts'] = at_bond(1.0)
        s['ising2'] = at_bond(0.0)
    return {k: normalise(v) for k, v in s.items()}


def score(h, Ls=(6, 8)):
    res = analyse(h, list(Ls), nev=2)
    a, b = Ls
    cc = res[b]['c_cas']; ce = res[b]['c_ent']
    v6, v8 = res[a]['v'], res[b]['v']
    ok = (res[a]['deg'] == 1 and res[b]['deg'] == 1 and np.isfinite(v8) and v8 > 0.05 and np.isfinite(v6) and v6 > 0
          and 0.8 < v8 / v6 < 1.25 and abs(cc - ce) < 0.35)
    base = float(min(cc, ce)) if np.isfinite(cc) else -5.0
    return (base if ok else base - 2.0), dict(c_cas=float(cc), c_ent=float(ce), v6=float(v6), v8=float(v8),
                                              deg=(res[a]['deg'], res[b]['deg']), ok=bool(ok))


if __name__ == '__main__':
    cls, seed, ns, nstep = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    rng = np.random.default_rng(seed)
    out = open(f'data/opt_{cls}_{seed}.jsonl', 'a')

    def log(tag, h, sc, info):
        row = dict(cls=cls, tag=tag, score=sc, **info, h=[[round(float(x), 6) for x in r] for r in h.real])
        out.write(json.dumps(row) + '\n'); out.flush()
        print(tag, round(sc, 3), {k: (round(v, 3) if isinstance(v, float) else v) for k, v in info.items()}, flush=True)

    pool = []
    # 1) random samples and perturbed seeds
    for name, h0 in seeds(cls).items():
        for eps in (0.0, 0.3, 0.6):
            h = normalise(h0 + eps * rand_bond(cls, rng)) if eps else h0
            sc, info = score(h); log(f'seed:{name}:eps{eps}', h, sc, info); pool.append((sc, h))
    for i in range(ns):
        h = rand_bond(cls, rng)
        sc, info = score(h); log(f'rand{i}', h, sc, info); pool.append((sc, h))
    # 2) (1+1)-ES from the best few, step size adapted (1/5 rule)
    pool.sort(key=lambda x: -x[0])
    for start in range(min(2, len(pool))):
        sc0, h0 = pool[start]
        sigma = 0.3
        for it in range(nstep):
            h = normalise(h0 + sigma * rand_bond(cls, rng))
            sc, info = score(h)
            if sc > sc0:
                h0, sc0 = h, sc; sigma *= 1.5
                log(f'es{start}:{it}', h, sc, info)
            else:
                sigma *= 0.9
            sigma = min(max(sigma, 0.02), 1.0)
        log(f'es{start}:final', h0, sc0, score(h0)[1])
