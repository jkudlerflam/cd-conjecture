"""Real endpoint matrices and exact spanning checks for the Majorana rotation formula."""
from fractions import Fraction as F
from spectrum import dense
import numpy as np


def alpha(n,i):
    d=2**n
    A=np.zeros((d,d))
    for j in range(d):
        A[j^(1<<i),j]=(-1)**(j%2**i).bit_count()
    return A


def compare(n,z):
    d=2**n
    m=-1.
    h=dense(n,1,1,m)
    A=np.linalg.solve(z*np.eye(len(h))-h,np.eye(len(h),d))[-2*d:-d].T
    # Undo the right species-zero gauge. Normalize for z above the spectrum.
    P=np.array([(-1)**j.bit_count() for j in range(d)])
    A=A*P*(-1)**n*np.sqrt(d)/np.linalg.norm(A)
    theta=np.arctan((z-m)/(z+m))
    B=np.eye(d)
    for i in range(n-1):
        B=B@(np.cos(theta)*np.eye(d)+np.sin(theta)*alpha(n,i)@alpha(n,i+1))
    return np.max(abs(A-B))


def rank(n):
    # Rational points on the circle, all with c<0 as for the comparison.
    count=2*n-3
    rows=[]
    for j in range(count):
        v=F(2*n+j+1,2*n)
        c,s=(1-v*v)/(1+v*v),2*v/(1+v*v)
        rows.append([s**i for i in range(n-1)]+[c*s**i for i in range(n-2)])
    for i in range(count):
        pivot=next(j for j in range(i,count) if rows[j][i])
        rows[pivot],rows[i]=rows[i],rows[pivot]
        for j in range(i+1,count):
            q=rows[j][i]/rows[i][i]
            rows[j]=[x-y*q for x,y in zip(rows[j],rows[i])]
    return count


if __name__=="__main__":
    for n in range(2,7):
        err=max(compare(n,z) for z in [6.,7.,8.])
        assert err<1.e-11
        print("n",n,"sweep_error","%.1e"%err)
    for n in range(2,19):
        print("n",n,"function_rank",rank(n),"spectator",2**((n+1)//2))
