import sys, time
from split_check import all_align_codes
d, rmax = int(sys.argv[1]), int(sys.argv[2])
for l in range(4, 8):
    for s in range(-(l-1), l):
        for rd in range(2, rmax+1):
            t=time.time(); n = sum(1 for _ in all_align_codes(d, l, s, s+rd, limit=20000))
            if n: print(l, s, rd, n, round(time.time()-t,1), flush=True)
