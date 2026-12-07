"""Literal seven-state trimer rules and compact exact aligned-band checks."""
from itertools import product
from pathlib import Path
import json
import sys

DATA = ('0','1')
ORDINARY = ('A','B')
HEADS = ORDINARY + ('XA','XB')
LETTERS = DATA + HEADS + ('W',)


def transitions():
    rules = []
    for s,b in product(HEADS,DATA):
        sign = 1 if s in ('A','XA') and b=='1' else -1
        rules.append(((s,b),(b,s),sign,'w' if s in ORDINARY else 'unit'))
    for s in ORDINARY:
        rules.append((('W',s),('W','X'+s),-1,'unit'))
        rules.append(((s,'W'),('W',s),1,'h'))
    rules += [(('A','1'),('B','0'),1,'g'),
              (('W','W'),('XA','B'),1,'lambda'),
              (('W','W'),('XB','A'),-1,'lambda')]
    return rules


def diagonal(left,right,a,D,U,lam,nu,tau,g,e):
    energies = dict(zip(LETTERS,(0,-e*tau*g*g,a,a,a+D,a+D,lam*lam/U+nu*tau)))
    return ((energies[left]+energies[right])/2
            + U*int((left in HEADS and right in HEADS) or (left in ORDINARY and right=='W'))
            + int(left=='W' and right in ('XA','XB')))


def check():
    # Reuse the documented generic Kronecker-sum solve and exact Sturm checker.
    # The trimer graph and its equal readout indices are built here.
    source = Path(__file__).resolve().parents[1]/'d8_wall_band_20261204'
    sys.path.insert(0,str(source))
    from check_finite import pair_hamiltonian, unit_circle_count
    from flint import fmpq, fmpq_mat

    charge=dict(zip(LETTERS,(0,2,-1,1,-1,1,0)))
    for before,after,_,_ in transitions():
        assert sum(charge[x] for x in before)==sum(charge[x] for x in after)
        assert sum(x not in DATA for x in before)==sum(x not in DATA for x in after)
    assert len(transitions())==15
    rows=[]
    for n in (1,2,3):
        size=2*n+1
        D=65536
        H=fmpq_mat(size,size)
        for i in range(size):
            H[i,i]=4+(D if i>=n else 0)+int(i==n)
        for i in range(n-1):
            H[i,i+1]=H[i+1,i]=fmpq(-1,4)
        for i in range(n,size-1):
            H[i,i+1]=H[i+1,i]=-1
        H[0,n]=H[n,0]=-1
        pair=pair_hamiltonian(H,H)
        src=fmpq_mat(size*size,1)
        src[(size-1)*size,0]=1
        x=pair.solve(src)
        left,right=fmpq_mat(size*size,n),fmpq_mat(size*size,n)
        for i,j in product(range(n), range(size)):
            l,r=i*size+j,j*size+i
            left[l,i],right[r,i]=x[l,0],x[r,0]
        T=-2*left.transpose()*pair.solve(right)
        level=fmpq(1,D**(2*(n+1))*10**(8*n))
        count=unit_circle_count(T,level)
        assert count==2*n
        rows.append(dict(n=n,mass=4,ordinary_hop='1/4',express_gap=D,
                         field=str(level),tree_size=size,exact_simple_Fermi_points=count))
    print(json.dumps(dict(physical_states=LETTERS,reversible_transitions=len(transitions()),
                          termination=1,finite_members=rows),indent=2))


if __name__=='__main__':
    check()
