"""Low-lying levels per residue content and T^m momentum (kidx = 0..kmax), via lad.py.
usage: python3 spectra.py POINT L N CONTENTS|all KMAX|k1,k2,.. NLEV [maxdim]
Writes one JSON line per (content, k) to data/spec_POINT.jsonl; energies in units of t_m (E/t)."""
import sys
from common import *
name, L, N = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
cs, nlev = sys.argv[4], int(sys.argv[6])
ks = [int(x) for x in sys.argv[5].split(',')] if ',' in sys.argv[5] else list(range(int(sys.argv[5]) + 1))
maxdim = int(sys.argv[7]) if len(sys.argv) > 7 else 3_000_000
M, t = model(name, L)
conts = cyc_reps(N, M.m) if cs == 'all' else [tuple(int(ch) for ch in w) for w in cs.split(',')]
out = open(os.path.join(HERE, 'data', 'spec_%s.jsonl' % name), 'a')
for c in conts:
    for k in ks:
        t0 = time.time()
        d = len(M.basis(c, k)[0])
        if d > maxdim:
            print(c, k, 'dim', d, 'skip', flush=True); continue
        e = M.levels(c, k, k=nlev) / t
        rec = dict(point=name, L=L, N=N, cont=''.join(map(str, c)), k=k, dim=d, E=[round(float(x), 9) for x in e],
                   sec=round(time.time() - t0, 1))
        out.write(json.dumps(rec) + '\n'); out.flush()
        print(rec['cont'], k, d, ' '.join('%.5f' % x for x in e), '%.1fs' % rec['sec'], flush=True)
