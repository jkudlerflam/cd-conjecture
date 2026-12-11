import sys; sys.argv=['x']
exec(open('thmR_indep.py').read().split("for k,v in res.items()")[0])
for k,v in res.items():
    print(k, {s:(complex(a).real.__round__(4),complex(b).real.__round__(4)) for s,(a,b) in v['sec_vals'].items()})
# naive comparison: fixed code-parity twist (no string-net gauge): use H_s with s=p0 throughout and plain c ops
R=Ring(5,mu=.3)
c1=res and None
