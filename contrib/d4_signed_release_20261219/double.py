"""Two singleton returns in the signed four-state model."""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve
from release import component, permitted, moves, params, transitions, residual


def double(n,hfactor=1,lratio=1):
    p,m,gap,w,h,l = map(float,params(n))
    h *= hfactor
    l *= hfactor*lratio
    f2 = m+p-10/9
    words,one = component(n)
    two = []
    for b in words:
        for i in range(n):
            for j in range(i+1,n+1):
                for a in "AB":
                    for c in "AB":
                        x = "AA1"+b[:i]+a+b[i:j]+c+b[j:]+"1"
                        if permitted(x,1):
                            two.append(x)
    def mat(basis,diag):
        index = {x:i for i,x in enumerate(basis)}
        q = sp.lil_matrix((len(index),)*2,dtype=complex)
        for j,x in enumerate(basis):
            for y,k,c in moves(x):
                q[index[y],j] += c*{"hop":w,"L":l,"R":h}[k]
        return q.tocsc()+diag*sp.eye(len(index))
    K1,K2 = mat(one,m+gap),mat(two,2*m+f2)
    index = {x:i for i,x in enumerate(two)}
    D = sp.lil_matrix((len(two),len(one)))
    for j,x in enumerate(one):
        for y,c in transitions(x):
            if y in index:
                D[index[y],j] += c
    U = np.zeros((len(one),len(words)))
    for j,x in enumerate(words):
        U[one.index("AAA1B"+x+"1"),j]=1
    return K1,K2,U,D.tocsc()


def fourth(n,hfactor=1,lratio=1):
    K1,K2,U,D=double(n,hfactor,lratio)
    W = D@spsolve(K1,U)
    return -W.conj().T@spsolve(K2,W)


def coeff(x,i):
    return np.dot(x.diagonal(),np.tile(np.repeat([-1,1],len(x)//(2<<i)),1<<i))/len(x)


if __name__=="__main__":
    for n in range(1,7):
        x = fourth(n)
        assert residual(x)>1e-4 and coeff(x,0).real < -1e-4
        assert residual(fourth(n,0))<1e-11
        print(n,"fixed reads X1",round(float(coeff(x,0).real),9),
              "zero reads scalar error below 1e-11")
