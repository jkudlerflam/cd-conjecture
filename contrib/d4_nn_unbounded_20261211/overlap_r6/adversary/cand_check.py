"""Own recheck of candidates/r6_ov_fusion.py and r6_ov_wallcarrier.py claims (bond files used as data only)."""
import sys, numpy as np, importlib.util
sys.path.insert(0, '.')
from adv6 import reach, components, digits
def load(name):
    p = f'../../candidates/{name}.py'
    spec = importlib.util.spec_from_file_location(name, p); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m
def enc(c, d=4):
    x = 0
    for a in c: x = x*d + a
    return x
F = load('r6_ov_fusion'); W = load('r6_ov_wallcarrier')
rng = np.random.default_rng(1)
# fusion: 3-object content transfer, OBC and PBC
for pbc in (False, True):
    h = F.bond(t=1.0, tf=0.83, ta=1.21, tb=0.67)
    a = enc([1,2,0,1,2,0,1,3,3,0]); b = enc([1,3,0,1,3,0,1,2,2,0])
    R = reach([a], h, 4, 10, pbc)
    print('fusion pbc', pbc, '{12,12,133} ~ {13,13,122}:', b in set(R.tolist()), 'sector dim', len(R))
# wallcarrier: invariants
def squeeze(D, keep):
    return [tuple(x for x in row if x in keep) for row in D]
for tw in (0.0, 0.7):
    h = W.bond(tw=tw, U=1.0, V=0.3)
    for L in (6, 7, 8):
        for pbc in (False,):
            n, lab = components(h, 4, L, pbc)
            D = digits(np.arange(4**L), 4, L)
            if tw == 0: inv = squeeze(D, {0,1,2})
            else: inv = [(tuple(x for x in r if x in (0,1)), int((r==2).sum())) for r in D]
            ninv = len(set(inv))
            # check each component has a single invariant
            comp_inv = {}
            bad = 0
            for i, (l, v) in enumerate(zip(lab, inv)):
                if comp_inv.setdefault(l, v) != v: bad += 1
            print(f'wallcarrier tw={tw} L={L} OBC: comps {n}, invariant classes {ninv}, violations {bad}')
