"""Build exact primal and dual certificates using numerical SDP proposals."""
import json
from math import ceil
import numpy as np
from observed import HERE, observed, rounded
from moment import solve
from certificate import positive, coeff, lower, upper, verify, SCALE, DEN


def integer(A, factor):
    return np.vectorize(lambda t: int(round(float(t)*factor)), otypes=[object])(A)


def pad(*pairs):
    k = 0
    while not all(positive((A+k*B).tolist()) for A, B in pairs):
        k = max(1, 2*k)
        assert k < 10**19
    return [(A+k*B).tolist() for A, B in pairs]


def dual(r, M, dual_slack):
    # Enforce vanishing of the coefficients of all unspecified entries.
    Z, W = [integer(b, 10**13) for b in dual_slack[:2]]
    phi = np.array(coeff(r, Z, W), dtype=object)
    Z[r:2*r, r:2*r] -= phi[2]
    if r == 4:
        for A, B in [(Z, phi[0]), (W, phi[1])]:
            A[:2, 2:4] -= B[:2, 2:4]
            A[2:4, :2] -= B[2:4, :2]
    anchor = np.kron(np.array([[2, 0, -1], [0, 2, 0], [-1, 0, 2]]),
                     np.eye(r, dtype=int))
    Z, W = pad((Z, anchor), (W, np.eye(3*r, dtype=int)))
    phi = np.array(coeff(r, Z, W), dtype=object)
    L = []
    for (k, i, T), proposal in zip(M, dual_slack[2::2]):
        n = len(T)
        X = integer(proposal, 10**13)
        Y = X+phi[k, i:i+n, i:i+n]
        I = np.eye(n, dtype=int)
        L.append(pad((X, I), (Y, I))[0])
    return Z, W, L


def generate(label):
    r, data = observed(*label)
    M = [(k, i, T.tolist()) for k, i, T in rounded(data, SCALE)]
    obs = [(k, i, np.array(T)/SCALE) for k, i, T in M]
    d, X, zz, status = solve(r, obs)
    Z, W, L = dual(r, M, zz)
    lo = lower(r, M, Z, W, L)
    for spare in [1, 3, 10, 30, 80]:
        hi = ceil(d*DEN)+spare
        gap, X, _, _ = solve(r, obs, hi/DEN)
        if gap <= 0:
            continue
        cert = [label, r, M, integer(X, SCALE).tolist(), hi, Z, W, L]
        try:
            upper(r, M, cert[3], hi)
        except AssertionError:
            continue
        verify(cert)
        print(*label, status, lo, hi, flush=True)
        return cert
    raise RuntimeError((label, d, lo))


if __name__ == "__main__":
    lengths = [18, 20, 22, 24, 26]
    items = [generate([L, mode, parity, geo])
             for L in lengths for mode in [1, 2, 3] for parity in ("even", "odd")
             for geo in ("positive", "negative", "joint")]
    (HERE/"certs.json").write_text("[\n"+",\n".join(
        json.dumps(v, separators=(",", ":")) for v in items)+"\n]\n")
