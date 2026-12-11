import itertools
def count(l,g):
    n=0
    for c in itertools.product('01',repeat=l):
        s=''.join(c)
        if s.endswith('1') and '0'*g not in s: n+=1
    return n
best={}
for l in range(1,16):
  for g in range(1,8):
    R=max(l+2*g+2,2*l+g+2); n=count(l,g)
    for r in range(R,31):
        if n>best.get(r,(0,))[0]: best[r]=(n,l,g)
for r in sorted(best): print(r,best[r], 'baseline',r-1, '2^floor(R/2)',2**(r//2))
