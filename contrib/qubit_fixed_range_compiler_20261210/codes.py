import itertools,sys
def overlaps(a,b):
    # some proper suffix of a equals proper prefix of b
    n=len(a)
    return any(a[n-k:]==b[:k] for k in range(1,n))
def search(l):
    words=[w for w in itertools.product('01',repeat=l) if not overlaps(w,w)]
    words=[''.join(w) for w in words]
    comp={w:set(v for v in words if v!=w and not overlaps(w,v) and not overlaps(v,w)) for w in words}
    best=[]
    def rec(cur,cand):
        nonlocal best
        if len(cur)>len(best): best=cur[:]
        if len(cur)+len(cand)<=len(best): return
        for i,w in enumerate(sorted(cand)):
            rec(cur+[w], cand & comp[w] - set(sorted(cand)[:i+1]))
    rec([],set(words))
    return best
if __name__=="__main__":
  for l in range(int(sys.argv[2]) if len(sys.argv)>2 else 2,int(sys.argv[1])+1):
      b=search(l); print(l,len(b),b,flush=True)

def fibonacci_code(l):
    """Explicit cross-bifix-free code 0 x 0 11, x without '11' (PROOF.md, Lemma 4)."""
    import itertools
    xs=[''.join(x) for x in itertools.product('01',repeat=l-4) if '11' not in ''.join(x)]
    return ['0'+x+'011' for x in xs]

def is_cross_bifix_free(code):
    return all(not overlaps(a,b) for a in code for b in code)
