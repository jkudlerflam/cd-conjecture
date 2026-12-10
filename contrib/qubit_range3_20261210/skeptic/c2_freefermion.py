"""C2 audit: JW-quadratic qubit chains with terms on r consecutive sites (Majorana displacement <= r-1).
Majoranas gamma_{2j}=a_j, gamma_{2j+1}=b_j.  H = (i/4) sum A_{mn} gamma_m gamma_n, A real antisymmetric,
translation invariant: A_{(j,al),(j+s,be)} = A_s[al,be], A_{-s} = -A_s^T.
Bloch: h(k) = i sum_s A_s e^{iks} (2x2 Hermitian, h(-k) = -conj(h(k))).
Crossings N = zeros of eigenvalues of h(k) over k in [0,2pi); c = N/4.
"""
import numpy as np, sys
rng = np.random.default_rng(1)

def bloch(As, k):
    """vectorized over k (array) -> (len(k),2,2)"""
    k = np.atleast_1d(k)
    R = len(As) - 1
    h = np.zeros((len(k), 2, 2), complex)
    for s in range(-R, R + 1):
        A = As[s] if s >= 0 else -As[-s].T
        h += 1j * A[None] * np.exp(1j * k * s)[:, None, None]
    return h

def random_As(R):
    As = [None] * (R + 1)
    a0 = rng.normal(); As[0] = np.array([[0, a0], [-a0, 0]])
    for s in range(1, R + 1):
        As[s] = rng.normal(size=(2, 2)) * rng.uniform(0, 2)
    return As

def crossings(As, M=None, tol=1e-6):
    """zeros of det h(k) on the circle counted WITH multiplicity (roots of z^{2R} det h(z) with |z|=1).
    Sign-change counting misses simultaneous crossings of both Nambu branches (number-conserving case)."""
    R = len(As) - 1
    n = 4 * R + 1
    zs = np.exp(2j * np.pi * np.arange(64) / 64)
    ks = 2 * np.pi * np.arange(64) / 64
    d = np.linalg.det(bloch(As, ks))            # Laurent poly in z, powers -2R..2R
    coef = np.fft.fft(d) / 64                   # coef[m] ~ power m (mod 64)
    c = np.array([coef[m % 64] for m in range(-2 * R, 2 * R + 1)])  # ascending powers
    p = c[::-1]                                 # highest first for np.roots (poly z^{2R} det)
    while abs(p[0]) < 1e-12: p = p[1:]
    rts = np.roots(p)
    return int(np.sum(np.abs(np.abs(rts) - 1) < tol ** 0.5 * 10))

def crossings_signchange(As, M=20000):
    ks = (np.arange(M) + 0.37) * 2 * np.pi / M
    # det h(k) = trig poly of degree <= 2R; count sign changes (simple zeros = single eigenvalue crossings)
    d = np.linalg.det(bloch(As, ks)).real
    return int(np.sum(np.sign(d) != np.sign(np.roll(d, 1))))

def entropy_slope(As, Ls=(16, 32, 64, 128), M=8192):
    """infinite-chain (M-site ring, twisted grid) interval entropies, c from S=(c/3)log l."""
    ks = (np.arange(M) + 0.5) * 2 * np.pi / M
    Sg = np.zeros((M, 2, 2), complex)
    w, v = np.linalg.eigh(bloch(As, ks))
    Sg = np.einsum('kab,kb,kcb->kac', v, np.sign(w), v.conj())
    # real-space sign matrix blocks: S_r = (1/M) sum_k e^{ikr} sign h(k)  (block (j, j+r))
    Lmax = max(Ls)
    Sr = {}
    for r in range(-Lmax, Lmax + 1):
        Sr[r] = np.tensordot(np.exp(1j * ks * r), Sg, axes=(0, 0)) / M
    out = []
    for L in Ls:
        G = np.zeros((2 * L, 2 * L), complex)
        for i in range(L):
            for j in range(L):
                G[2*i:2*i+2, 2*j:2*j+2] = Sr[j - i]
        nu = np.linalg.eigvalsh((G + G.conj().T) / 2)
        p = np.clip((1 + nu) / 2, 1e-15, 1 - 1e-15)
        out.append(0.5 * np.sum(-p * np.log(p) - (1 - p) * np.log(1 - p)))
    out = np.array(out)
    slopes = 3 * np.diff(out) / np.diff(np.log(Ls))
    return out, slopes

if __name__ == '__main__':
    # random search for max crossings
    for R in (1, 2, 3):
        best = 0; hist = {}
        for t in range(3000 if R < 3 else 1500):
            N = crossings(random_As(R), M=4000)
            hist[N] = hist.get(N, 0) + 1; best = max(best, N)
        print(f"range r={R+1} sites (Majorana displacement {R}): max crossings {best} -> c_max found {best/4}; bound 4R={4*R}; histogram {dict(sorted(hist.items()))}")
    # TJ example: H = t1 sum (XX+YY)_{i,i+1} + t2 sum (XZX+YZY)_{i,i+2}.
    # XX+YY on (j,j+1): X_jX_{j+1} = -i b_j a_{j+1}, Y_jY_{j+1} = i a_j b_{j+1}  (a=X-string, b=Y-string, Z=-i a b)
    # XZX: X_j Z_{j+1} X_{j+2} = -i b_j a_{j+2};  YZY = i a_j b_{j+2}.
    # H=(i/4) sum A gamma gamma: term coefficient t*(-i) b_j a_{j+s} => (i/4)(A_{b a}-A_{a b}) ... set A_s[1,0]=-2t, A_s[0,1]=+2t*? see derivation in REVIEW.md
    for t1, t2 in ((1.0, 0.0), (1.0, 0.5), (1.0, 0.99), (1.0, 1.5), (1.0, 3.0), (0.0, 1.0)):
        As = [np.zeros((2, 2)), np.zeros((2, 2)), np.zeros((2, 2))]
        for s, t in ((1, t1), (2, t2)):
            # t*(-i b_j a_{j+s} + i a_j b_{j+s}) = (i/4)[A_s(a,b) a_j b_{j+s} + A_s(b,a) b_j a_{j+s}]*2 (antisym partner)
            # (i/4)*2*A gamma gamma => coefficient i A/2 ; need i A_s(a,b)/2 = i t -> A_s(a,b)=2t ; i A_s(b,a)/2 = -i t -> A_s(b,a)=-2t
            As[s] = np.array([[0, 2 * t], [-2 * t, 0]])
        N = crossings(As)
        S, sl = entropy_slope(As)
        print(f"TJ t1={t1} t2={t2}: crossings {N} -> c={N/4}; entropy slopes (16-32,32-64,64-128) {np.round(sl,3)}")
    # random range-3 with 8 crossings: entropy check
    found = 0
    for t in range(4000):
        As = random_As(2)
        if crossings(As, 4000) == 8:
            S, sl = entropy_slope(As)
            print(f"random range-3 chain with 8 crossings: entropy slopes {np.round(sl,3)}")
            found += 1
            if found == 3: break
