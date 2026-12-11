"""Pure-Python (no numpy) entanglement fits for open chains, used by the solver and by analyze_c.py.

Calabrese-Cardy, open chain:  S(x) = (c/6) ln[(2L/pi) sin(pi x/L)] + b, with x = block-bond positions (multiples
of the block size, so the period-8 Friedel oscillation at nu = 1/8 is sampled at one phase only).
Windows: 'all' drops the outermost bond on each side; 'central' keeps L/4 <= x <= 3L/4."""
import math


def _linfit(X, Y):
    n = len(X); mx = sum(X) / n; my = sum(Y) / n
    sxx = sum((x - mx) ** 2 for x in X)
    if n < 2 or sxx == 0: return float('nan'), float('nan'), float('nan')
    a = sum((x - mx) * (y - my) for x, y in zip(X, Y)) / sxx; b = my - a * mx
    res = math.sqrt(sum((y - a * x - b) ** 2 for x, y in zip(X, Y)) / max(n - 2, 1))
    return a, b, res


def bond_positions(L, nbonds):
    bs = L // (nbonds + 1)
    return [(i + 1) * bs for i in range(nbonds)]


def cc_fit(S, L, window='all'):
    xs = bond_positions(L, len(S))
    pts = [(x, s) for x, s in zip(xs, S)]
    if window == 'all': pts = pts[1:-1] if len(pts) > 4 else pts
    elif window == 'central': pts = [(x, s) for x, s in pts if L / 4 <= x <= 3 * L / 4]
    if len(pts) < 3: return dict(c=float('nan'), b=float('nan'), rms=float('nan'), npts=len(pts))
    X = [math.log(2 * L / math.pi * math.sin(math.pi * x / L)) / 6 for x, _ in pts]
    c, b, rms = _linfit(X, [s for _, s in pts])
    return dict(c=c, b=b, rms=rms, npts=len(pts))


def s_mid(S):
    return S[len(S) // 2] if len(S) % 2 else S[len(S) // 2 - 1]   # bond at L/2 (odd number of bonds)


def c_pair(L1, S1, L2, S2):
    """Open-chain midpoint estimator: S_mid = (c/6) ln L + const."""
    return 6 * (S2 - S1) / math.log(L2 / L1)
