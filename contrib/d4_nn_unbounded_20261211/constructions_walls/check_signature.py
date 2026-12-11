"""Endpoint-signature checks for two-carrier wall readouts (see SIGNATURE.md).

1. Involution lemma: In(Pi M + M^T Pi) = In(Pi) whenever M + M^T > 0 and Pi is a symmetric
   permutation matrix (Pi^2 = I).  Random test.
2. Single-rail carriers (no express): left carrier = arbitrary positive-definite Jacobi chain with
   the source at its right end, right carrier = another one with the source at its left end,
   readout one site in from the wall as in the eight-state bond.  Reports the histogram of
   endpoint signatures sig(T + T^T).  Claim [numerical]: |sig| <= 1 always.
3. Two-rail (express) left carrier, as in d=8: signature reaches n in the hierarchical regime.
Runtime: about a minute.  OMP_NUM_THREADS=1.
"""
import numpy as np, json, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from transfer import transfer, chain, endpoint_sig

rng = np.random.default_rng(11)
out = {}

# 1. involution lemma
res = {}
for n in range(2, 11):
    perms = []
    for t in range(500):
        # random involution: random pairing of a random subset
        idx = rng.permutation(n); k = rng.integers(0, n//2+1)
        Pi = np.eye(n)
        for a in range(k):
            i, j = idx[2*a], idx[2*a+1]
            Pi[[i, j]] = Pi[[j, i]]
        X = rng.normal(size=(n, n))*np.exp(2*rng.normal(size=(n, 1)))
        Ssym = X@X.T + 1e-8*np.eye(n)
        A = rng.normal(size=(n, n)); A = A - A.T
        M = Ssym + 3*A                    # symmetric part positive definite
        ev = np.linalg.eigvalsh(Pi@M + M.T@Pi)
        evP = np.linalg.eigvalsh(Pi)
        perms.append(bool((ev > 0).sum() == (evP > 0).sum() and (ev < 0).sum() == (evP < 0).sum()))
    res[n] = all(perms)
out['involution_lemma_all_pass'] = res

# 2. single rail, random Jacobi carriers
hist = {}
for n in range(2, 11):
    m = n+2; h = {}
    for t in range(300):
        def rchain():
            a = rng.uniform(0.5, 6)
            d = a + rng.uniform(0, 3, m)*rng.integers(0, 2)
            w = rng.uniform(0.02, 0.6, m-1)*a*rng.choice([-1, 1], m-1)
            hh = np.diag(d)+np.diag(w, 1)+np.diag(w, -1)
            return hh if np.linalg.eigvalsh(hh).min() > 0.02 else None
        hL, hR = rchain(), rchain()
        if hL is None or hR is None:
            continue
        T = transfer(hL, m-1, [i+1 for i in range(n)], hR, 0, list(range(n)))
        s = endpoint_sig(T); h[s] = h.get(s, 0)+1
    hist[n] = h
out['single_rail_signature_hist'] = {str(k): {str(a): b for a, b in v.items()} for k, v in hist.items()}

# 3. express (two rail) left carrier, d=8 geometry
expr = {}
for n in [2, 3, 4]:
    m = n+2
    for w, D in [(0.5, 1e3), (0.3, 1e4)]:
        hL = chain(m, 4.0, w, D); hR = chain(m, 4.0, w, D)
        T = transfer(hL, 2*m-1, [i+1 for i in range(n)], hR, 0, list(range(n)))
        expr[f'n={n},w={w},D={D}'] = endpoint_sig(T)
out['express_signature'] = expr
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'signature_checks.json'), 'w'), indent=1)
