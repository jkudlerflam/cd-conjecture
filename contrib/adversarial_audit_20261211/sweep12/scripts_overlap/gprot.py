import itertools,sys
l,g,L=map(int,sys.argv[1:4])
codes=[''.join(c) for c in itertools.product('01',repeat=l) if c[-1]=='1' and '0'*g not in ''.join(c)]
def legal_parse(s):
    # ring: find markers; legal iff s decomposes cyclically into words 1c followed by >=g zeros
    if '1' not in s: return ()
    # rotate so string starts at a marker: a 1 preceded by >= g zeros
    for r in range(L):
        t=s[r:]+s[:r]
        if t[0]=='1' and t.endswith('0'*g): break
    else: return None
    i=0;labs=[]
    while i<L:
        if t[i]=='0': i+=1; continue
        w=t[i+1:i+1+l]
        if len(w)<l or w not in codes: return None
        j=i+1+l; z=0
        while j<L and t[j]=='0': z+=1; j+=1
        if z<g: return None
        labs.append(w); i=j
    return tuple(sorted(labs))
hop=[('0'*g+'1'+c+'0'*(g+1),'0'*(g+1)+'1'+c+'0'*g) for c in codes]
sw=[('1'+a+'0'*g+'1'+b,'1'+b+'0'*g+'1'+a) for a in codes for b in codes if a!=b]
pats=hop+[(q,p) for p,q in hop]+sw
bad=0;nleg=0;ill2leg=0
for x in range(2**L):
    s=format(x,'0%db'%L); p=legal_parse(s)
    if p is not None: nleg+=1
    for a,b in pats:
        k=len(a)
        for y in range(L):
            win=(s+s)[y:y+k]
            if win==a:
                s2=list(s)
                for m in range(k): s2[(y+m)%L]=b[m]
                s2=''.join(s2); p2=legal_parse(s2)
                if p is not None and p2!=p: bad+=1
                if p is None and p2 is not None: ill2leg+=1
print('n',len(codes),'R',max(len(pats[0][0]),len(sw[0][0]) if sw else 0),'legal',nleg,'legal->bad',bad,'illegal->legal',ill2leg)
