"""Exhaustive-in-codes (up to a cap) scan of SPLIT designs for overall range T: all l, s, r_d <= T, r_p <= T.
usage: split_scan.py d T lmin lmax cap"""
import sys, time, json
from split_check import all_align_codes, maxpen_ok
d, T, lmin, lmax, cap = map(int, sys.argv[1:6]); t0 = time.time(); total = 0; capped = False
for l in range(lmin, lmax + 1):
    for rd in range(2, T + 1):
        for s in range(-(l - 1), l):
            n = 0
            for W in all_align_codes(d, l, s, s + rd, limit=cap):
                n += 1
                ok = False
                for rp in range(l, T + 1):
                    ok, _ = maxpen_ok(W, l, s, s + rd, rp)
                    if ok:
                        print(json.dumps(dict(d=d, T=T, l=l, s=s, rd=rd, rp=rp, W=[format(w, '0%db' % l) for w in W])), flush=True)
                        sys.exit(0)
            total += n; capped |= (n >= cap)
    print('done l', l, 'codes', total, 'capped', capped, round(time.time() - t0, 1), flush=True)
print('none', d, T, 'codes tested', total, 'capped(not exhaustive)' if capped else 'exhaustive', flush=True)
