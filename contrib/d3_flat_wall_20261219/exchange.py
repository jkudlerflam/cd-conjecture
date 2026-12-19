"""Certified leading coefficients as polynomials in the second wall hop."""
from flint import acb, arb, arb_mat
import numpy as np
from validate_moves import adj, ball, block, labels, I

points = [(x,y) for x in (-1,0,1) for y in (-1,0,1)]


def basis(x,y):
    r = x*x+y*y
    return [1,x,y,x*x,y*y,x*y,x*r,y*r,r*r]


def evaluate(x,y,level=0):
    hop = (acb(1),acb(x,y))
    M,e = block(2,hop,level)
    N,f = block(3,hop,level)
    N = N-np.kron(M,ball(I))-np.kron(ball(I),M)
    f += 2*arb(2).sqrt()*e

    def project(L,error,i,j):
        ops = labels(2 if len(L)==4 else 3,level)
        v = np.trace(adj(acb(0,1)*ops[i]@ops[j])@L)/len(L)
        assert v.imag.contains(0) or abs(v.imag)<error
        return v.real+arb(0,error.upper())

    return [project(M,e,0,1)+project(M,e,2,3)+project(N,f,2,3),
            project(M,e,1,2),project(N,f,1,4),project(N,f,1,3),
            project(N,f,2,4)]


# Integer centres in units of 1/1000, in basis order.
rows = [[32856,0,0,0,0],
        [0,-553,0,0,0],
        [0,0,0,12658,19866],
        [-484781,0,0,0,0],
        [-591225,0,25801,0,0],
        [0,0,0,0,0],
        [0,-5698,0,0,0],
        [0,0,0,-19251,-111352],
        [135184,0,0,0,0]]


def validate():
    M = arb_mat([basis(x,y) for x,y in points])
    coeff = M.inv()*arb_mat([evaluate(x,y) for x,y in points])
    for i,row in enumerate(rows):
        print("row",i,*(coeff[i,j].str(10) for j in range(5)))
        for j,c in enumerate(row):
            assert abs(1000*coeff[i,j]-c)<1


if __name__=="__main__":
    validate()
