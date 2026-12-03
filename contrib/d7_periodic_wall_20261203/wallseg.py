"""Order lambda^2 g^2 one-body Hamiltonian of the seven-letter head-wall chain.

Letters L0 L1 R0 R1 W A B.  Ground pattern per cell: W W R^n (static wall head,
walker head, n data).  Rules (all amplitudes 1 here, plus Hermitian conjugates):
  neutral walk  W R_a -> L_a W            port  W W -> A B (-1), W W -> B A (+1)
  hand-off      C W   -> W C              transit C R_a -> L_a C  (sign s_C(a))
  active walk   C R_a -> R_a C (s_C(a))   conversion R1 A -> R0 B (+1)
  s_A(a) = (-1)^a, s_B = 1;  L-R and R-L adjacencies forbidden.
  Diagonal: Delta on each charged head, D on each 'L C', Db on each charged head
  with a head (W, A, B) on its right.

A *geometry* records only data types (L/R) and head types (W neutral, C charged).
Without conversion the data keep their order and values, so after the gauge
(-1)^(sum over A heads of the occupied bits on their left) the conversion-free
Hamiltonian K is the same sign-free matrix for every payload and both charge
species (see the audit, wall/README.md).  Conversion is diagonal in geometry.

Segments.  A segment word is prefix + cell_0 + 'W' + cell_1 + ... + cell_{K-1} + suffix,
cell = L^p W R^(n-p) with the walker at p.  Every walker of the segment is
explicit (its clock amplitude enters the source and its motion enters K).
The letter 'X' is a hard wall: a head for the adjacency penalty and for the
L/R typing, but it never moves, is never charged and takes part in no port.
  hard  : prefix 'X', suffix 'X'      (bulk-block extraction)
  audit : prefix 'RW', suffix 'W'     (the open segment of the December 3 audit)

Two evaluation modes.
  finite Db : the full reachable geometry graph, K = hops + diag, h = -Y^T K^-1 Y.
  leading   : the coefficient of Db^-2.  With P the zero-penalty geometries,
              Db P K^-1 S -> A_PP^-1 (one hop out of the source, divided by its
              penalty count) and K^-1 -> P A_PP^-1 P  (audit, wall/README.md).
"""
import itertools
from math import cos, sin, pi, sqrt, prod

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl

RULES = {"WR": ("LW",), "LW": ("WR",), "WC": ("CW",), "CW": ("WC",),
         "CR": ("LC", "RC"), "LC": ("CR",), "RC": ("CR",)}
TEMPLATES = {"hard": ("X", "X"), "audit": ("RW", "W")}


def clock(n, w0=1.0):
    th = pi / (n + 2)
    v = [sqrt(2 / (n + 2)) * sin((p + 1) * th) for p in range(n + 1)]
    return v, -2 * w0 * cos(th)


def neutral_words(n, K, template):
    pre, suf = TEMPLATES[template]
    v, _ = clock(n)
    for ps in itertools.product(range(n + 1), repeat=K):
        word = pre + "W".join("L" * p + "W" + "R" * (n - p) for p in ps) + suf
        yield word, prod(v[p] for p in ps), ps


def legal(word, k):
    win = word[max(k - 1, 0):k + 3]
    return "LR" not in win and "RL" not in win


def penalty(word):
    return sum(1 for x, y in zip(word, word[1:]) if x == "C" and y in "CWX")


def neighbours(word):
    for k in range(len(word) - 1):
        for rep in RULES.get(word[k:k + 2], ()):
            new = word[:k] + rep + word[k + 2:]
            if legal(new, k):
                yield new


class Segment:
    """Geometry graph and sources for one segment.

    mode='full'    : all geometries reachable from the port words.
    mode='leading' : zero-penalty geometries reachable from the port words by one
                     hop and then zero-penalty hops only.
    """

    lu_max = 60_000

    def __init__(self, n, K, template="hard", mode="full", Delta=4.0, D=6.0, maxstates=None):
        self.n, self.K, self.template, self.mode = n, K, template, mode
        self.Delta, self.D = Delta, D
        v, Ecl = clock(n)
        self.E0 = K * Ecl
        ports = {}                      # charged port word -> (amplitude, port cut)
        self.port_clock = {}            # charged port word -> walker positions (for exact amplitudes)
        for word, amp, ps in neutral_words(n, K, template):
            for k in range(len(word) - 1):
                if word[k:k + 2] == "WW":
                    cw = word[:k] + "CC" + word[k + 2:]
                    assert cw not in ports
                    ports[cw] = (amp, sum(ch in "LR" for ch in word[:k]))
                    self.port_clock[cw] = ps
        self.ports = ports
        self.nbits = sum(ch in "LR" for ch in next(iter(ports)))
        if mode == "full":
            words = list(ports)
            index = {w: i for i, w in enumerate(words)}
            rows, cols = [], []
            i = 0
            while i < len(words):
                for new in neighbours(words[i]):
                    j = index.get(new)
                    if j is None:
                        j = index[new] = len(words)
                        words.append(new)
                    rows.append(i); cols.append(j)
                i += 1
                if maxstates and len(words) > maxstates:
                    raise MemoryError("more than %d geometries" % maxstates)
        else:
            words, index, rows, cols = [], {}, [], []
            seed = {}
            for pw, (amp, c) in ports.items():
                pen = penalty(pw)
                assert pen >= 1
                for new in neighbours(pw):
                    if penalty(new) == 0:
                        seed.setdefault(new, []).append((pw, amp / pen, c))
            for w in seed:
                index[w] = len(words); words.append(w)
            i = 0
            while i < len(words):
                for new in neighbours(words[i]):
                    if penalty(new):
                        continue
                    j = index.get(new)
                    if j is None:
                        j = index[new] = len(words)
                        words.append(new)
                    rows.append(i); cols.append(j)
                i += 1
            self.seed = seed
        self.words, self.index = words, index
        N = len(words)
        self.N = N
        hops = sp.coo_matrix((-np.ones(len(rows)), (rows, cols)), shape=(N, N)).tocsr()
        assert abs(hops - hops.T).max() == 0 if N else True
        self.hops = hops
        self.pen = np.array([penalty(w) for w in words], dtype=float)
        self.base = np.array([2 * Delta + D * w.count("LC") for w in words]) - self.E0
        # charge data
        cut = np.zeros((N, 2), dtype=int)
        conv = np.zeros((N, 2), dtype=bool)
        for i, w in enumerate(words):
            pos = [k for k, ch in enumerate(w) if ch == "C"]
            assert len(pos) == 2
            for s, k in enumerate(pos):
                cut[i, s] = sum(ch in "LR" for ch in w[:k])
                conv[i, s] = k > 0 and w[k - 1] == "R"
        self.cut, self.conv = cut, conv
        # sources, one column per distinct port cut (unsigned clock amplitude)
        cuts = sorted({c for _, c in ports.values()})
        self.portcuts = cuts
        src = np.zeros((N, len(cuts)))
        if mode == "full":
            for pw, (amp, c) in ports.items():
                src[index[pw], cuts.index(c)] += amp
        else:
            for w, lst in seed.items():
                for pw, a, c in lst:
                    src[index[w], cuts.index(c)] += a
        self.src = src

    # ---------------------------------------------------------------- linear algebra
    def factor(self, Db=None):
        if self.mode == "full":
            diag = self.base + Db * self.pen
        else:
            assert not self.pen.any()
            diag = self.base
        Kmat = (self.hops + sp.diags(diag)).tocsc()
        self.margin = float(np.min(diag - np.asarray(abs(self.hops).sum(axis=1)).ravel()))
        # margin > 0 is strict diagonal dominance (then K is SPD and ||K^-1||_inf <= 1/margin)
        self.Kmat = Kmat
        if self.N <= self.lu_max:
            self.lu = spl.splu(Kmat)
        else:
            self.lu = _PCG(Kmat.tocsr(), diag)
        self.Xc = self.lu.solve(self.src)
        self.src_resid = float(np.max(abs(Kmat @ self.Xc - self.src))) if self.N else 0.0
        return self

    # ---------------------------------------------------------------- payload algebra
    def gauge(self, payload, sig):
        """(-1)^(sum over A charges of occupied bits left of the charge), per geometry."""
        par = np.zeros(self.N, dtype=int)
        pl = sorted(payload)
        for s in (0, 1):
            if sig[s] == "A":
                for b in pl:
                    par += (b < self.cut[:, s])
        return 1 - 2 * (par % 2)

    def X(self, payload, sig):
        """K^-1 S for the gauged source of one payload and one orientation."""
        coef = np.array([(-1) ** sum(1 for b in payload if b < c) for c in self.portcuts], dtype=float)
        x = self.Xc @ coef
        return -x if sig == "AB" else x

    def Y(self, payload, mid, sigm):
        f = set(payload) ^ set(mid)
        assert len(f) == 1
        f = f.pop()
        y = np.zeros(self.N)
        for sig in ("AB", "BA"):
            xs = None
            for s in (0, 1):
                sig2 = list(sig); sig2[s] = "B" if sig[s] == "A" else "A"; sig2 = "".join(sig2)
                if sig2 != sigm:
                    continue
                if sig[s] == "A" and not (f in payload and f not in mid):
                    continue
                if sig[s] == "B" and not (f not in payload and f in mid):
                    continue
                mask = self.conv[:, s] & (self.cut[:, s] - 1 == f)
                if not mask.any():
                    continue
                if xs is None:
                    xs = self.X(payload, sig)
                y += mask * self.gauge(mid, sigm) * self.gauge(payload, sig) * xs
        return y

    def mids(self, payload):
        out = []
        for f in range(self.nbits):
            m = frozenset(set(payload) ^ {f})
            out.append((m, "BB" if f in payload else "AA"))
        return out

    def heff(self, bras, kets):
        """-sum_mid Y(bra)^T K^-1 Y(ket) for lists of payload sets (frozensets)."""
        H = np.zeros((len(bras), len(kets)))
        mids = {}
        for j, p in enumerate(kets):
            for m in self.mids(p):
                mids.setdefault(m, [[], []])[1].append(j)
        for i, p in enumerate(bras):
            for m in self.mids(p):
                if m in mids:
                    mids[m][0].append(i)
        for (m, sigm), (bi, kj) in mids.items():
            if not bi or not kj:
                continue
            Yk = np.column_stack([self.Y(kets[j], m, sigm) for j in kj])
            if not Yk.any():
                continue
            Yb = np.column_stack([self.Y(bras[i], m, sigm) for i in bi])
            Z = self.lu.solve(Yk)
            H[np.ix_(bi, kj)] -= Yb.T @ Z
        return H

    def one_body(self):
        """One-body matrix eps (nbits x nbits) and vacuum energy at order g^2."""
        one = [frozenset([a]) for a in range(self.nbits)]
        H1 = self.heff(one, one)
        e0 = self.heff([frozenset()], [frozenset()])[0, 0]
        return H1 - e0 * np.eye(self.nbits), e0

    def g0_energies(self, payloads):
        """Order g^0 (lambda^2) energies -S^T K^-1 S for each payload (diagonal)."""
        out = []
        for p in payloads:
            coef = np.array([(-1) ** sum(1 for b in p if b < c) for c in self.portcuts], dtype=float)
            s = self.src @ coef
            x = self.Xc @ coef
            out.append(-2 * float(s @ x))       # two orientations, equal contributions
        return np.array(out)


class _PCG:
    """Jacobi-preconditioned conjugate gradients for large segments (K is SPD and
    strictly diagonally dominant).  Stops at relative residual 1e-15 or when the
    residual stalls; the achieved residual is recorded in .worst."""

    def __init__(self, A, diag, tol=1e-15, maxiter=5000):
        self.A, self.dinv, self.tol, self.maxiter = A, 1.0 / diag, tol, maxiter
        self.worst = 0.0

    def _one(self, b):
        x = self.dinv * b
        r = b - self.A @ x
        z = self.dinv * r
        p = z.copy()
        rz = r @ z
        nb = np.linalg.norm(b) or 1.0
        for it in range(self.maxiter):
            if np.linalg.norm(r) <= self.tol * nb:
                break
            Ap = self.A @ p
            a = rz / (p @ Ap)
            x += a * p
            r -= a * Ap
            z = self.dinv * r
            rz2 = r @ z
            p = z + (rz2 / rz) * p
            rz = rz2
        res = np.linalg.norm(b - self.A @ x) / nb
        self.worst = max(self.worst, res)
        return x

    def solve(self, B):
        if B.ndim == 1:
            return self._one(B)
        return np.column_stack([self._one(B[:, j]) for j in range(B.shape[1])])


def free_fermion_prediction(eps, e0, pairs):
    """Matrix of e0 + sum eps_xy c_x^dag c_y on the given two-particle basis (Jordan-Wigner order)."""
    idx = {p: a for a, p in enumerate(pairs)}
    nb = eps.shape[0]
    pred = np.zeros((len(pairs), len(pairs)))
    for p in pairs:
        occ = sorted(p)
        for x in occ:
            for y in range(nb):
                if y != x and y in p:
                    continue
                q = set(p); q.discard(x)
                s1 = (-1) ** sum(1 for z in q if z < x)
                s2 = (-1) ** sum(1 for z in q if z < y)
                q.add(y)
                pred[idx[frozenset(q)], idx[p]] += s1 * s2 * eps[y, x]
    pred += e0 * np.eye(len(pairs))
    return pred
