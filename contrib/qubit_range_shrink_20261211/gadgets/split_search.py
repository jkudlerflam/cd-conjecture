"""Search for SPLIT designs: ALIGN gate of range r_d <= T and a maximal conserved penalty of range r_p <= T
whose zero set is exactly the legal set (maxpen_ok).  usage: split_search.py d T lmin lmax [maxcodes]"""
import sys, time, json
from split_check import all_align_codes, maxpen_ok, varying
d, T, lmin, lmax = map(int, sys.argv[1:5]); maxc = int(sys.argv[5]) if len(sys.argv) > 5 else 2000
t0 = time.time()
for l in range(lmin, lmax + 1):
    for rd in range(2, T + 1):
        for s in range(-(l - 1), l):
            n = 0
            for W in all_align_codes(d, l, s, s + rd, limit=maxc):
                n += 1
                for rp in range(l, T + 1):
                    ok, nall = maxpen_ok(W, l, s, s + rd, rp)
                    if ok:
                        print(json.dumps(dict(d=d, T=T, l=l, s=s, rd=rd, rp=rp, W=[format(w, '0%db' % l) for w in W],
                                              t=round(time.time()-t0, 1))), flush=True)
                        sys.exit(0)
                if n >= maxc: break
            if n: print('tried', l, rd, s, n, round(time.time()-t0, 1), flush=True)
print('none', d, T, flush=True)
