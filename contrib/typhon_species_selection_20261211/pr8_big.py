"""PR8 species-selection tolerance at larger sizes: SU(n) Heisenberg ring H = J sum_i P_{i,i+1} (J = 1,
P = label swap), the label (squeezed) Hamiltonian used in
contrib/d4_nn_unbounded_20261211/overlap_r6/manybody/heis_pr8.py.  Same physics and same threshold definitions;
this version is matrix-free (one int32 neighbour table per bond, H v = sum_b v[nbr_b]), resumable, shardable
over contents, and the threshold step is pure Python so it can be re-run anywhere.

Modes
  energies --n n --N N [--shard i/k] --out FILE   ground energy of every content (sorted partition of N into
                                                  n parts, zeros allowed); appends one JSON line per content,
                                                  skips contents already in FILE (resume).
  combine FILE... [--ref heis_pr8.jsonl] --out F  D_c from the energies (needs every content of each (n, N)).
  bench --counts 5,5,5 --threads 1,2,4            matvec timing, to decide whether threads help.

Thresholds (identical to heis_pr8.py): species self-energies eps ascending, ground content = argmin over
contents of E(content) + eps . content.  By rearrangement the best species assignment of a sorted partition
puts the largest count on the smallest eps, so only sorted partitions are needed.
  Dc_lin : eps_a = a D/(n-1)        Dc_one : eps = (0, ..., 0, D)
Dc = largest D (bisection on [0, 40], 50 steps) at which the ground content still has all n species.
"""
import os, sys, json, time, argparse, math


# ----------------------------------------------------------------------------------------- pure Python helpers
def partitions(N, k, mx=None):
    """Non-increasing k-tuples of non-negative ints summing to N."""
    if mx is None: mx = N
    if k == 0:
        if N == 0: yield ()
        return
    for a in range(min(N, mx), -1, -1):
        if a * k < N: break
        for r in partitions(N - a, k - 1, a): yield (a,) + r


def multinom(p):
    d = math.factorial(sum(p))
    for x in p: d //= math.factorial(x)
    return d


def shard_of(parts, k):
    """Greedy balance by dimension (largest first); deterministic."""
    load = [0] * k; out = {}
    for p in sorted(parts, key=lambda p: (-multinom(p), p)):
        i = min(range(k), key=lambda j: (load[j], j)); out[p] = i; load[i] += multinom(p)
    return out, load


def key(p): return ','.join(map(str, p))


# ----------------------------------------------------------------------------------------- numerics
def gen_codes(counts, n, np):
    """All base-n codes (digit i = label at site i, weight n**i) with the given content, sorted ascending.
    Built least-significant digit first; each new digit is the most significant so far, so concatenating the
    per-digit blocks in digit order keeps the array sorted."""
    N = sum(counts)
    codes = np.zeros(1, np.int64)
    rem = np.array([counts], np.int16)
    for pos in range(N):
        pw = n ** pos; nc = []; nr = []
        for a in range(n):
            m = rem[:, a] > 0
            if not m.any(): continue
            nc.append(codes[m] + a * pw)
            if pos < N - 1:
                r = rem[m]; r[:, a] -= 1; nr.append(r)
        codes = np.concatenate(nc)
        if pos < N - 1: rem = np.concatenate(nr)
        del nc, nr
    return codes


def build_nbr(codes, n, N, np, chunk=1 << 22):
    D = len(codes)
    idt = np.int32 if D < 2 ** 31 - 1 else np.int64
    nbr = np.empty((N, D), idt)
    pw = [n ** i for i in range(N)]
    for i in range(N):
        j = (i + 1) % N
        for lo in range(0, D, chunk):
            c = codes[lo:lo + chunk]
            a = (c // pw[i]) % n
            b = (c // pw[j]) % n
            new = c + (b - a) * (pw[i] - pw[j])
            idx = np.searchsorted(codes, new)
            if not np.array_equal(codes[np.minimum(idx, D - 1)], new):
                raise RuntimeError('neighbour lookup failed')
            nbr[i, lo:lo + chunk] = idx
    return nbr


def make_matvec(nbr, threads, np, chunk=1 << 20):
    N, D = nbr.shape
    bounds = [(lo, min(D, lo + chunk)) for lo in range(0, D, chunk)]
    pool = None
    if threads > 1 and len(bounds) > 1:
        from concurrent.futures import ThreadPoolExecutor
        pool = ThreadPoolExecutor(threads)
    counter = [0]

    def mv(v):
        v = np.ascontiguousarray(v, dtype=np.float64).ravel()
        out = np.empty(D)

        def work(b):
            lo, hi = b
            acc = out[lo:hi]
            np.take(v, nbr[0, lo:hi], out=acc)
            tmp = np.empty(hi - lo)
            for k in range(1, N):
                np.take(v, nbr[k, lo:hi], out=tmp); acc += tmp
        if pool is None:
            for b in bounds: work(b)
        else:
            list(pool.map(work, bounds))
        counter[0] += 1
        return out
    return mv, counter, pool


def ground_energy(counts, n, np, sla, seed, tol, threads, ncv):
    N = sum(counts)
    t0 = time.time()
    if max(counts) == N:
        return dict(E=float(N), dim=1, matvecs=0, resid=0.0, t_build=0.0, t_eig=0.0, method='ferro')
    codes = gen_codes(counts, n, np)
    nbr = build_nbr(codes, n, N, np); D = len(codes); del codes
    t1 = time.time()
    if D <= 2000:
        H = np.zeros((D, D))
        for k in range(N): np.add.at(H, (np.arange(D), nbr[k]), 1.0)
        w, V = np.linalg.eigh(H); E = float(w[0]); vec = V[:, 0]; nmv = 0; method = 'dense'
        resid = float(np.linalg.norm(H @ vec - E * vec)); pool = None
    else:
        mv, counter, pool = make_matvec(nbr, threads, np)
        op = sla.LinearOperator((D, D), matvec=mv, dtype=np.float64)
        v0 = np.random.default_rng(seed).standard_normal(D)
        cur_ncv = ncv; method = 'eigsh'
        for attempt in range(3):
            try:
                w, V = sla.eigsh(op, k=1, which='SA', tol=tol, ncv=cur_ncv, v0=v0, maxiter=20000)
                break
            except sla.ArpackNoConvergence:
                cur_ncv *= 2; method = 'eigsh-retry'
        else:
            raise RuntimeError('eigsh did not converge')
        E = float(w[0]); vec = V[:, 0] / np.linalg.norm(V[:, 0])
        resid = float(np.linalg.norm(mv(vec) - E * vec)); nmv = counter[0]
    if pool is not None: pool.shutdown()
    return dict(E=E, dim=int(D), matvecs=int(nmv), resid=resid, t_build=t1 - t0, t_eig=time.time() - t1,
                method=method)


def cmd_energies(args):
    import numpy as np, scipy.sparse.linalg as sla
    n, N = args.n, args.N
    parts = list(partitions(N, n))
    si, sk = map(int, args.shard.split('/'))
    owner, load = shard_of(parts, sk)
    mine = sorted([p for p in parts if owner[p] == si], key=lambda p: (multinom(p), p))
    done = set()
    if os.path.exists(args.out):
        for line in open(args.out):
            r = json.loads(line)
            if r.get('n') == n and r.get('N') == N: done.add(tuple(r['content']))
    threads = args.threads or int(os.environ.get('SLURM_CPUS_PER_TASK', '1'))
    print(json.dumps(dict(event='start', n=n, N=N, shard=args.shard, contents=len(mine), done=len(done),
                          states=sum(multinom(p) for p in mine), threads=threads)), flush=True)
    for p in mine:
        if p in done: continue
        seed = args.seed + 1000003 * n + 1009 * N + parts.index(p)
        r = ground_energy(p, n, np, sla, seed, args.tol, threads, args.ncv)
        rec = dict(n=n, N=N, content=list(p), seed=seed, tol=args.tol, threads=threads, **r)
        with open(args.out, 'a') as f: f.write(json.dumps(rec) + '\n')
        print(json.dumps(rec), flush=True)
    print(json.dumps(dict(event='done', n=n, N=N, shard=args.shard)), flush=True)


def thresholds(n, N, E):
    """E: dict sorted-partition tuple -> ground energy.  Returns record like heis_pr8.py plus takeover contents."""
    parts = list(E)

    def gs(eps):
        best = None
        for p in parts:
            v = E[p] + sum(e * c for e, c in zip(eps, p))
            if best is None or v < best[0] - 1e-13: best = (v, p)
        return best[1]

    def thresh(epsf, hi=40.0):
        lo = 0.0
        if min(gs(epsf(hi))) > 0: return None, None
        for _ in range(50):
            mid = (lo + hi) / 2
            if min(gs(epsf(mid))) > 0: lo = mid
            else: hi = mid
        return lo, list(gs(epsf(hi)))
    lin = lambda D: [a * D / (n - 1) for a in range(n)]
    one = lambda D: [0.0] * (n - 1) + [D]
    Dl, tl = thresh(lin); Do, to = thresh(one)
    return dict(n=n, N=N, gs0=list(gs([0.0] * n)), Dc_lin=Dl, Dc_one=Do, takeover_lin=tl, takeover_one=to,
                Dc_lin_n2=None if Dl is None else Dl * n * n, Dc_one_n2=None if Do is None else Do * n * n)


def cmd_combine(args):
    recs = {}
    for fn in args.files:
        for line in open(fn):
            r = json.loads(line)
            if 'content' in r: recs.setdefault((r['n'], r['N']), {})[tuple(r['content'])] = r
    ref = {}
    if args.ref:
        for line in open(args.ref):
            r = json.loads(line); ref[(r['n'], r['N'])] = r
    out = []
    for (n, N) in sorted(recs):
        got = recs[(n, N)]; need = set(partitions(N, n))
        missing = sorted(need - set(got))
        if missing:
            print(f'n={n} N={N}: {len(missing)} of {len(need)} contents missing, skipped', flush=True); continue
        E = {p: got[p]['E'] for p in need}
        s = thresholds(n, N, E)
        s['max_resid'] = max(got[p]['resid'] for p in need)
        s['states'] = sum(got[p]['dim'] for p in need)
        s['cpu_sec'] = sum(got[p]['t_build'] + got[p]['t_eig'] for p in need)
        if (n, N) in ref:
            rr = ref[(n, N)]
            s['ref_Dc_lin'] = rr['Dc_lin']; s['ref_Dc_one'] = rr['Dc_one']
            if 'E' in rr:
                s['ref_max_dE'] = max(abs(E[tuple(map(int, k.split(',')))] - v) for k, v in rr['E'].items())
        out.append(s)
        print(json.dumps(s), flush=True)
    with open(args.out, 'w') as f:
        for s in out: f.write(json.dumps(s) + '\n')


def cmd_bench(args):
    import numpy as np
    counts = tuple(map(int, args.counts.split(','))); n = len(counts); N = sum(counts)
    t0 = time.time(); codes = gen_codes(counts, n, np); nbr = build_nbr(codes, n, N, np); tb = time.time() - t0
    v = np.random.default_rng(1).standard_normal(len(codes)); res = dict(counts=list(counts), dim=len(codes),
                                                                         t_build=tb, matvec_sec={})
    ref = None
    for th in map(int, args.threads.split(',')):
        mv, _, pool = make_matvec(nbr, th, np)
        mv(v); t0 = time.time()
        for _ in range(args.reps): w = mv(v)
        res['matvec_sec'][th] = (time.time() - t0) / args.reps
        if ref is None: ref = w
        assert np.allclose(w, ref)
        if pool is not None: pool.shutdown()
    print(json.dumps(res), flush=True)
    if args.out:
        with open(args.out, 'a') as f: f.write(json.dumps(res) + '\n')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); sub = ap.add_subparsers(dest='mode', required=True)
    a = sub.add_parser('energies'); a.add_argument('--n', type=int, required=True)
    a.add_argument('--N', type=int, required=True); a.add_argument('--shard', default='0/1')
    a.add_argument('--out', required=True); a.add_argument('--tol', type=float, default=1e-10)
    a.add_argument('--ncv', type=int, default=20); a.add_argument('--threads', type=int, default=0)
    a.add_argument('--seed', type=int, default=20261211)
    c = sub.add_parser('combine'); c.add_argument('files', nargs='+'); c.add_argument('--ref')
    c.add_argument('--out', required=True)
    b = sub.add_parser('bench'); b.add_argument('--counts', required=True); b.add_argument('--threads', default='1')
    b.add_argument('--reps', type=int, default=5); b.add_argument('--out')
    args = ap.parse_args()
    {'energies': cmd_energies, 'combine': cmd_combine, 'bench': cmd_bench}[args.mode](args)
