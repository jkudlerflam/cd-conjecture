"""Rerun contrib/quartet_lock_bound_20261125/r4_to_xi.py with the exact XYZ decay rate (xyz_exact.py) in place of the
mass law M = 0.0798 (g/0.2)^{1/(2-x)}.  Everything else, including the analogue calibration rows, is unchanged."""
import os, sys, io, contextlib
HERE = os.path.dirname(os.path.abspath(__file__)); SRC = os.path.join(HERE, '..', 'quartet_lock_bound_20261125')
sys.path.insert(0, HERE); import xyz_exact as X
cache = {}
def xi_exact(g):
    key = round(g, 9)
    if key not in cache: cache[key] = float(1 / X.kappa(g, guess=(0.6, 1.0) if g < 0.05 else None)[0])
    return cache[key]
for label, patch in (('mass law (as published)', None), ('exact Baxter decay rate', xi_exact)):
    src = open(os.path.join(SRC, 'r4_to_xi.py')).read()
    g = {'__file__': os.path.join(SRC, 'r4_to_xi.py'), '__name__': '__main__'}
    if patch is not None:
        src = src.replace('\nRES = cal(', '\nxi = __xi_exact__\nRES = cal(', 1); assert 'xi = __xi_exact__' in src; g['__xi_exact__'] = patch
    buf = io.StringIO()
    cwd = os.getcwd(); os.chdir(SRC)
    try:
        with contextlib.redirect_stdout(buf): exec(compile(src, 'r4_to_xi.py', 'exec'), g)
    finally: os.chdir(cwd)
    print(f'===== {label} =====')
    print('\n'.join(l for l in buf.getvalue().splitlines() if ': xi = ' in l or 'R4(p153)' in l or 'would read' in l))
    print()
