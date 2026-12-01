"""Independent re-verification of a stored certificate from its rational root brackets.
Rebuilds the exact transfer matrix, recomputes the determinant error bound, re-evaluates the exact
determinant at every stored bracket end, and re-separates all pair sums.  Usage: python3 verify_cert.py 3 4 ..."""
import sys, json
from fractions import Fraction as F
import mpmath as mp
from certify import Band, k_lower, k_upper, iv_endpoints

def verify(n):
    c = json.load(open('certificates/cert_n%d.json' % n))
    m = n - 1
    band = Band(n, F(c['Delta']), F(c['D']), F(c['mu']), F(c['kappa_re']), F(c['kappa_im']))
    err = band.det_error_bound()
    br = [(F(a), F(b)) for a, b in c['root_brackets_t']]
    ok = len(br) == 2*m
    mind = None
    for (tl, tr) in br:
        dl, dr = band.det(tl), band.det(tr)
        ok = ok and tl < tr and dl*dr < 0 and abs(dl) > err and abs(dr) > err
        mind = min(abs(dl), abs(dr)) if mind is None else min(mind, abs(dl), abs(dr))
    ok = ok and all(br[i][1] < br[i+1][0] for i in range(len(br)-1))
    mp.iv.dps = 80
    kiv = [(k_lower(tl), k_upper(tr)) for tl, tr in br]
    tp_lo, tp_hi = iv_endpoints(2*mp.iv.pi)
    items = []
    for a in range(2*m):
        for b in range(a, 2*m):
            lo, hi = kiv[a][0] + kiv[b][0], kiv[a][1] + kiv[b][1]
            if hi < 0: lo, hi = lo + tp_lo, hi + tp_hi
            elif lo < 0: ok = False
            items.append((lo, hi))
    items.sort()
    gap = min([items[i+1][0] - items[i][1] for i in range(len(items)-1)] + [items[0][0] + tp_lo - items[-1][1]])
    ok = ok and gap > 0 and items[-1][1] < tp_lo
    out = dict(n=n, verified=bool(ok), fermi_points=len(br), min_abs_det_at_bracket_ends=float(mind),
               det_error_bound=float(err), min_pair_sum_gap=float(gap))
    print(out); return out

if __name__ == "__main__":
    res = [verify(int(a)) for a in sys.argv[1:]]
    json.dump(res, open('certificates/verify_%s.json' % '_'.join(sys.argv[1:]), 'w'), indent=1)
