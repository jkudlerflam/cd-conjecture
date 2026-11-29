"""Independent physical-word projection of Team A background controls.
Standard library only; no carrier code imported.
"""
from pathlib import Path
import hashlib
import itertools
import json
import math
import time


def rank(rows, tolerance=1e-11):
    a=[list(map(float,row)) for row in rows]
    if not a:return 0
    pivot=0
    for col in range(len(a[0])):
        if pivot==len(a):break
        p=max(range(pivot,len(a)),key=lambda i:abs(a[i][col]))
        if abs(a[p][col])<tolerance:continue
        a[pivot],a[p]=a[p],a[pivot]
        scale=a[pivot][col]
        a[pivot]=[v/scale for v in a[pivot]]
        for i in range(len(a)):
            if i!=pivot:
                scale=a[i][col]
                a[i]=[x-scale*y for x,y in zip(a[i],a[pivot])]
        pivot+=1
    return pivot


def profiles(n):
    p=[2/(n+2)*math.sin(math.pi*(j+1)/(n+2))**2 for j in range(n+1)]
    assert abs(sum(p)-1)<1e-13
    gamma=[sum(p[i+1:]) for i in range(n)]
    ell=[sum(p[i+2:]) for i in range(n-1)]
    right=[sum(p[:i+1]) for i in range(n-1)]
    assert max([abs(ell[i]+right[i]-(1-p[i+1])) for i in range(n-1)]+[0])<1e-13
    return p,gamma,ell,right


def literal_projection(n):
    p,gamma,ell,right=profiles(n)
    bits=list(itertools.product((0,1),repeat=n))
    index={b:i for i,b in enumerate(bits)}
    names=('NL','NR','LLreal','RRreal','LLimag','RRimag')
    matrices={name:[[0j for _ in bits] for _ in bits] for name in names}
    for col,b in enumerate(bits):
        for j,weight in enumerate(p):
            word=tuple('L'+str(x) for x in b[:j])+('W',)+tuple('R'+str(x) for x in b[j:])
            for side in ('L','R'):
                matrices['N'+side][col][col]+=weight*word.count(side+'1')
            for loc in range(n):
                pair=word[loc:loc+2]
                if pair[0][0] not in ('L','R') or pair[1][0]!=pair[0][0] or pair[0]==pair[1]:continue
                changed=word[:loc]+pair[::-1]+word[loc+2:]
                newbits=tuple(int(x[1]) for x in changed if x!='W')
                row=index[newbits]
                side=pair[0][0]*2
                matrices[side+'real'][row][col]+=weight
                matrices[side+'imag'][row][col]+=weight*(1j if pair[0][1]=='0' else -1j)
    residuals={}
    for name,matrix in matrices.items():
        h=[[0j for _ in range(n)] for _ in range(n)]
        if name in ('NL','NR'):
            for i in range(n):h[i][i]=gamma[i] if name=='NL' else 1-gamma[i]
        else:
            weights=ell if name.startswith('LL') else right
            for i,w in enumerate(weights):
                h[i][i+1]=w*(1j if name.endswith('imag') else 1)
                h[i+1][i]=h[i][i+1].conjugate()
        predicted=[[0j for _ in bits] for _ in bits]
        for col,b in enumerate(bits):
            for j in range(n):
                if not b[j]:continue
                y=list(b)
                sign=(-1)**sum(y[:j]);y[j]=0
                for i in range(n):
                    if y[i] or h[i][j]==0:continue
                    z=y.copy()
                    sign2=(-1)**sum(z[:i]);z[i]=1
                    predicted[index[tuple(z)]][col]+=sign*sign2*h[i][j]
        residuals[name]=max(abs(matrix[i][j]-predicted[i][j]) for i in range(len(bits)) for j in range(len(bits)))
        assert residuals[name]<1e-12
    return dict(n=n,code_dimension=2**n,clock_probabilities=p,gamma=gamma,LL=ell,RR=right,
                full_Fock_residuals=residuals)


def ranks(n):
    p,gamma,ell,right=profiles(n)
    off=n-1
    zeros=[0.]*off
    diagzero=[0.]*n
    fields=[[1.]*n+zeros+zeros,gamma+zeros+zeros]
    leftreal=diagzero+ell+zeros
    rightreal=diagzero+right+zeros
    leftimag=diagzero+zeros+ell
    rightimag=diagzero+zeros+right
    matchedreal=[a+b for a,b in zip(leftreal,rightreal)]
    matchedimag=[a+b for a,b in zip(leftimag,rightimag)]
    out=dict(n=n,matched_real=rank(fields+[matchedreal]),
             matched_complex=rank(fields+[matchedreal,matchedimag]),
             independent_real=rank(fields+[leftreal,rightreal]),
             independent_complex=rank(fields+[leftreal,rightreal,leftimag,rightimag]))
    expected=(1,1,1,1) if n==1 else ((3,4,3,4) if n==2 else (3,4,4,6))
    assert tuple(out[key] for key in ('matched_real','matched_complex','independent_real','independent_complex'))==expected
    return out


def main():
    start=time.monotonic()
    out=dict(scope='Projected physical background controls, not carrier elimination or CFT.',
             projections=[literal_projection(n) for n in range(1,6)],ranks=[ranks(n) for n in range(1,9)],
             all_checks_passed=True)
    out['elapsed_seconds']=time.monotonic()-start
    out['source_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({key:out[key] for key in ('all_checks_passed','elapsed_seconds','source_sha256')},indent=2))


if __name__=='__main__':main()
