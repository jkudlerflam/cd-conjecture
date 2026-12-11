"""Does ONE traversal letter suffice for aligned readout?  (D4_PORT.md, Proposition 3)

Left carrier: emitted as X (non-reading, express, charge of A) at the right end, runs to the left end, switches to
the ordinary A rail, converts A->B at D_{i+1}, then B walks back on the ordinary rail and is absorbed at the right end
(no second traversal letter).  Right carrier as in the d=8 bond (B out from D_0, converts B->A at D_j, A returns).
Compared with the two-letter express (B returns on X_B).  Prints endpoint signatures and the ratio of the second to
the first singular value of T (rank-one diagnostic).  Generic leading-order formula with separate source and sink:
T_ij = <sink| R (C^L_i x 1) R (1 x C^R_j) R |src> + (other time order),  R = (h_L x 1 + 1 x h_R)^{-1}.
"""
import numpy as np

def rail(m, a, w):
    return a*np.eye(m) - w*(np.eye(m, k=1)+np.eye(m, k=-1))

def left_single(m, a, w, D):
    # sites: X_0..X_{m-1} | A_0..A_{m-1} | B_0..B_{m-1}
    N = 3*m; h = np.zeros((N, N))
    h[:m, :m] = rail(m, a+D, 1.0); h[m:2*m, m:2*m] = rail(m, a, w); h[2*m:, 2*m:] = rail(m, a, w)
    h[0, m] = h[m, 0] = -1.0                       # switch X_0 -- A_0
    return h, m-1, 3*m-1, (lambda r: (m+r, 2*m+r))  # src X_{m-1}, sink B_{m-1}, conversion A_r -> B_r

def left_double(m, a, w, D):
    # X^A rail | A rail | B rail | X^B rail ; out on X^A, back on X^B
    N = 4*m; h = np.zeros((N, N))
    h[:m, :m] = rail(m, a+D, 1.0); h[m:2*m, m:2*m] = rail(m, a, w)
    h[2*m:3*m, 2*m:3*m] = rail(m, a, w); h[3*m:, 3*m:] = rail(m, a+D, 1.0)
    h[0, m] = h[m, 0] = -1.0; h[2*m, 3*m] = h[3*m, 2*m] = -1.0
    return h, m-1, 4*m-1, (lambda r: (m+r, 2*m+r))

def right(m, a, w):
    # B rail | A rail ; src B_0, conversion B_j -> A_j, sink A_0
    N = 2*m; h = np.zeros((N, N)); h[:m, :m] = rail(m, a, w); h[m:, m:] = rail(m, a, w)
    return h, 0, m, (lambda r: (r, m+r))

def T_matrix(L, Rr, n):
    hL, sL, kL, cL = L; hR, sR, kR, cR = Rr
    nL, nR = hL.shape[0], hR.shape[0]
    R2 = np.linalg.inv(np.kron(hL, np.eye(nR)) + np.kron(np.eye(nL), hR))
    src = np.zeros(nL*nR); src[sL*nR+sR] = 1
    snk = np.zeros(nL*nR); snk[kL*nR+kR] = 1
    x = R2@src; y = R2@snk               # R2 symmetric
    T = np.zeros((n, n))
    for i in range(n):
        a, b = cL(i+1); CL = np.zeros((nL, nL)); CL[b, a] = 1
        CLx = np.kron(CL, np.eye(nR))
        for j in range(n):
            a2, b2 = cR(j); CR = np.zeros((nR, nR)); CR[b2, a2] = 1
            CRx = np.kron(np.eye(nL), CR)
            T[i, j] = y@CLx@R2@CRx@x + y@CRx@R2@CLx@x
    return T

if __name__ == '__main__':
    for n in [2, 3, 4]:
        m = n+2
        for w, D in [(0.5, 1e3), (0.3, 1e4)]:
            for name, Lf in [('single X', left_single), ('X_A+X_B', left_double)]:
                T = T_matrix(Lf(m, 4.0, w, D), right(m, 4.0, w), n)
                ev = np.linalg.eigvalsh(T+T.T); sv = np.linalg.svd(T, compute_uv=False)
                print(f'n={n} w={w} D={D:g} {name:9s} sig={int((ev>0).sum()-(ev<0).sum()):+d}  s2/s1={sv[1]/sv[0]:.2e}')
