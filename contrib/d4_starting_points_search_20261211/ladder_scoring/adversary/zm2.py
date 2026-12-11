"""Large-size zero modes: one build per sector, reused for real and twisted solves, nev=1.
usage: python3 zm2.py L N [V] [phi]   -> appends to data/zm.jsonl"""
import sys, json, time, numpy as np
from ladk import Sector, mv_real
L, N = int(sys.argv[1]), int(sys.argv[2]); V = float(sys.argv[3]) if len(sys.argv) > 3 else -2.2
phi = float(sys.argv[4]) if len(sys.argv) > 4 else 0.25
h = N // 2; rec = dict(L=L, N=N, V=V, phi=phi)
S = Sector(L, (0, h, h), V=V)
x = np.random.rand(S.D); t0 = time.time(); mv_real(S.ptr, S.col, S.val, S.diag, x); mv_real(S.ptr, S.col, S.val, S.diag, x)
print('044 dim', S.D, 'nnz', len(S.col), 'build %.0fs' % S.tb, 'matvec %.2fs' % ((time.time() - t0) / 2), flush=True)
def run(lbl, **kw):
    t0 = time.time(); e = S.levels(1, tol=1e-9, **kw)[0]; print(lbl, '%.9f' % e, '%.0fs' % (time.time() - t0), flush=True); return float(e)
rec['dim'] = S.D
rec['E0'] = [run('E0')]
psi = S.vec.astype(np.complex128)
rec['twist_s'] = {str(phi): run('twist_s', phi=(0, phi, -phi), v0=psi)}
rec['twist_c'] = run('twist_c', phi=(0, phi, phi), v0=psi)
del S
S = Sector(L, (0, h + 1, h - 1), V=V); print('move dim', S.D, 'build %.0fs' % S.tb, flush=True)
rec['E_move'] = run('E_move'); rec['Delta_s'] = 2 * (rec['E_move'] - rec['E0'][0])
open('data/zm.jsonl', 'a').write(json.dumps(rec) + '\n'); print(rec, flush=True)
