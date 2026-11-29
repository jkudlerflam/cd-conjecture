"""Independent 2-flavour sea/Wick check using only the Python standard library.

Analytic 2x2 spectral projectors + composite Gauss-Legendre integration;
the quartic contraction is derived by differentiating its Wick energy.
No scipy quadrature, eigensolver or author contraction routine is imported.
"""
import argparse
import cmath
import itertools
import json
import math
from pathlib import Path
import time


def matrix(rec):
    return [[complex(float(a), float(b)) for a, b in zip(ar, br)]
            for ar, br in zip(rec["real"], rec["imaginary"])]


def gauss(n=24):
    nodes = []
    for j in range(1, n+1):
        x = math.cos(math.pi*(j-.25)/(n+.5))
        for _ in range(20):
            p0, p1 = 1., x
            for k in range(2, n+1):
                p0, p1 = p1, ((2*k-1)*x*p1-(k-1)*p0)/k
            derivative = n*(x*p1-p0)/(x*x-1)
            step = p1/derivative
            x -= step
            if abs(step) < 2e-16:
                break
        nodes.append((x, 2/((1-x*x)*derivative*derivative)))
    return nodes


def symbol(T, M, k):
    z = cmath.exp(1j*k)
    return [[T[i][j]*z+T[j][i].conjugate()/z+M[i][j] for j in range(2)] for i in range(2)]


def projector(H):
    a, d = H[0][0].real, H[1][1].real
    z = (H[0][1]+H[1][0].conjugate())/2
    determinant = a*d-abs(z)**2
    if determinant > 0:
        return [[1.+0j, 0j], [0j, 1.+0j]] if a+d < 0 else [[0j]*2 for _ in range(2)]
    radius = math.sqrt(((a-d)/2)**2+abs(z)**2)
    return [[.5-(a-d)/(4*radius), -z/(2*radius)],
            [-z.conjugate()/(2*radius), .5+(a-d)/(4*radius)]]


def covariance(T, M, roots, subdivisions):
    rho0 = [[0j]*2 for _ in range(2)]; rho1 = [[0j]*2 for _ in range(2)]
    nodes = gauss()
    cuts = [-math.pi]+sorted(roots)+[math.pi]
    for a, b in zip(cuts, cuts[1:]):
        for piece in range(subdivisions):
            left = a+(b-a)*piece/subdivisions; right = a+(b-a)*(piece+1)/subdivisions
            center, radius = (left+right)/2, (right-left)/2
            for node, weight in nodes:
                k = center+radius*node
                P = projector(symbol(T, M, k)); phase = cmath.exp(-1j*k)
                factor = radius*weight/(2*math.pi)
                for i, j in itertools.product(range(2), repeat=2):
                    rho0[i][j] += factor*P[i][j]
                    rho1[i][j] += factor*phase*P[i][j]
    return [[rho0[i % 2][j % 2] if i//2 == j//2 else
             (rho1[i][j-2] if i < 2 else rho1[j][i-2].conjugate())
             for j in range(4)] for i in range(4)]


def wick_energy(U, pairs, rho):
    return sum(U[a][b]*(rho[k][i]*rho[l][j]-rho[l][i]*rho[k][j])
               for a, (i, j) in enumerate(pairs) for b, (k, l) in enumerate(pairs))


def gradient(U, pairs, rho):
    shift = [[0j]*4 for _ in range(4)]

    def derivative(entries):
        step = .125
        plus, minus = [r.copy() for r in rho], [r.copy() for r in rho]
        for i, j, value in entries:
            plus[i][j] += step*value; minus[i][j] -= step*value
        # This polynomial is quadratic, so the central derivative has no step error.
        return (wick_energy(U, pairs, plus)-wick_energy(U, pairs, minus))/(2*step)

    for i in range(4):
        shift[i][i] = derivative([(i, i, 1)]).real
        for j in range(i+1, 4):
            real = derivative([(i, j, 1), (j, i, 1)]).real/2
            imag = derivative([(i, j, 1j), (j, i, -1j)]).real/2
            shift[i][j] = complex(real, imag); shift[j][i] = complex(real, -imag)
    return shift


def root_scan(T, M):
    def det(k):
        H = symbol(T, M, k)
        return H[0][0].real*H[1][1].real-abs((H[0][1]+H[1][0].conjugate())/2)**2
    roots=[]; points=[-math.pi+2*math.pi*j/1024 for j in range(1025)]
    for a,b in zip(points,points[1:]):
        fa,fb=det(a),det(b)
        if fa*fb>=0:
            continue
        for _ in range(50):
            mid=(a+b)/2; fm=det(mid)
            if fa*fm<=0: b=mid
            else: a=mid;fa=fm
        roots.append((a+b)/2)
    return roots


def max_difference(a,b):
    return max(abs(x-y) for ar,br in zip(a,b) for x,y in zip(ar,br))


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--wick",type=Path,required=True)
    parser.add_argument("--coefficient",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args(); started=time.monotonic()
    w=json.loads(args.wick.read_text()); c=json.loads(args.coefficient.read_text())
    T,M=matrix(w['reference_hopping']),matrix(w['reference_onsite'])
    roots=[r['k'] for r in w['reference_symbol']['roots']]
    U,pairs=matrix(c['quartic']),c['pair_indices']
    target=matrix(w['frames']['leading_free_sea']['covariance'])
    target_shift=matrix(w['frames']['leading_free_sea']['quadratic_contraction'])
    rows=[]; previous=None
    for subdivisions in (16,32,64,128):
        rho=covariance(T,M,roots,subdivisions)
        shift=gradient(U,pairs,rho)
        h=matrix(c['quadratic']); corrected=[[h[i][j]+shift[i][j] for j in range(4)] for i in range(4)]
        gamma=list(map(float,c['metadata']['gamma'])); chi=float(c['parameters']['chi'])
        bulkT=[[corrected[i][j+2] for j in range(2)] for i in range(2)]
        bulkM=[[corrected[i][j]+corrected[i+2][j+2]+(chi*gamma[i] if i==j else 0)
                for j in range(2)] for i in range(2)]
        newroots=root_scan(bulkT,bulkM)
        expected=[r['k'] for r in w['frames']['leading_free_sea']['symbol']['roots']]
        rows.append(dict(subdivisions=subdivisions,nodes_per_piece=24,
                         covariance_max_entry_difference_from_scipy=max_difference(rho,target),
                         covariance_max_entry_change=None if previous is None else max_difference(rho,previous),
                         derivative_contraction_max_entry_difference=max_difference(shift,target_shift),
                         independently_bracketed_roots=newroots,
                         maximum_root_difference=max(abs(a-b) for a,b in zip(newroots,expected))
                             if len(newroots)==len(expected) else None))
        previous=rho
    out=dict(scope="Independent leading-free-sea covariance and retained-quartic Wick identity; no interacting self-energy or CFT claim",
             method="analytic 2x2 projectors, composite Gauss-Legendre, direct Wick-energy derivatives, real determinant bisection",
             point=c['point'],rows=rows,runtime_seconds=time.monotonic()-started)
    args.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))


if __name__=='__main__':main()
