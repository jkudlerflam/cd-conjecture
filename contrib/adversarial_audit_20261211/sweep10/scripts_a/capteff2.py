import numpy as np
R=[("C0","XC"),("0C","CX"),("DX","XD")]
mv={}
for a,b in R: mv.setdefault(a,[]).append(b); mv.setdefault(b,[]).append(a)
def nb(w):
    L=len(w)
    for i in range(L):
        j=(i+1)%L; p=w[i]+w[j]
        for b in mv.get(p,[]):
            x=list(w);x[i]=b[0];x[j]=b[1];yield ''.join(x)
def comp(w):
    S={w};q=[w]
    while q:
        x=q.pop()
        for y in nb(x):
            if y not in S:S.add(y);q.append(y)
    return sorted(S)
def teff(k,mu,L):
    S=comp('C'+'D'*k+'C'+'0'*(L-k-2));ix={s:i for i,s in enumerate(S)};n=len(S)
    H=np.zeros((n,n))
    for s in S:
        H[ix[s],ix[s]]=mu*s.count('X')
        for y in nb(s): H[ix[s],ix[y]]+=-1.0
    e=np.linalg.eigvalsh(H)[:L]
    return (e.max()-e.min())/4*mu**(k+1)
for mu in [8,16,32]:
    print(mu,[round(teff(k,mu,k+8+(k%2)),5) for k in range(4)])
