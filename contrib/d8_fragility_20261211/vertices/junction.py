"""[exact] Order-g^0..g^4 two-cell pair return of the eight-state family for general n.

Parameterised generalisation of
contrib/d8_microscopic_matching_20261207/coefficient_check.py (N=2 hard-coded there).
Same literal physical bond (d8_wall_band_20261204/bond.py), same word contraction,
same JW convention: payload basis = product((0,1), repeat=2n), bits ordered
L_0..L_{n-1} R_0..R_{n-1}, b0 most significant; fermion signs as in quadratic_transfer.

Pair return  -S^dag (K0 + g V)^{-1} S = h0 + g^2 h2 + g^4 h4 + ...
   h0 = -S^dag R S,  h2 = -(VRS)^dag R (VRS),  h4 = -(VRVRS)^dag R (VRVRS)
in units of lambda^2 (so g^2 h2 ~ lambda^2 g^2 = t^12 band, g^4 h4 ~ t^14).
"""
from collections import defaultdict
from functools import cache
from itertools import product
from pathlib import Path
import sys

from flint import arb, arb_mat, ctx, fmpq, fmpq_mat

WALL_DIR = Path(__file__).resolve().parents[2] / "d8_wall_band_20261204"
sys.path.insert(0, str(WALL_DIR))
from bond import BULK, DATA, HEADS, LETTERS, full_bond  # noqa: E402

MEMBERS = {
    # COEFFICIENT.md member (the only one with a published g^4 entry)
    "coef_n2": dict(n=2, a=4, D=64, walk=fmpq(1, 2), termination=1),
    # check_finite.py walk-1/8 members (termination 0)
    **{f"wall_n{n}": dict(n=n, a=4, D=4096, walk=fmpq(1, 8), termination=0) for n in (2, 3, 4, 5, 6, 10)},
}


def kronecker_sum(left, right, size):
    result = fmpq_mat(size ** 2, size ** 2)
    for i, j, k in product(range(size), repeat=3):
        if left[i, k]:
            result[size*i+j, size*k+j] += left[i, k]
        if right[j, k]:
            result[size*i+j, size*i+k] += right[j, k]
    return result


class Member:
    def __init__(self, n, a, D, walk, termination, prec=None):
        """prec=None: exact rationals. prec=bits: arb ball arithmetic (rigorous enclosures) for the
        vectors and the Gram matrices; blocks, gauge and the Kronecker inverse stay exact."""
        self.prec = prec
        if prec:
            ctx.prec = prec
        self.MAT = arb_mat if prec else fmpq_mat
        self.nz = (lambda x: not x.is_zero()) if prec else bool
        self.N, self.A, self.D, self.WALK, self.TERM = n, a, D, fmpq(walk), termination
        self.M = n + 2
        self.SIZE = 2 * self.M
        self.BITS = list(product((0, 1), repeat=2 * n))
        self.DIM = len(self.BITS)
        self._build()

    # ---------------- physical words -----------------
    def transitions(self):
        pairs = list(product(LETTERS, repeat=2))
        w = float(self.WALK)
        assert fmpq(*w.as_integer_ratio()) == self.WALK
        base = full_bond(w, self.D, 0, 0, 4, a=self.A, termination=self.TERM)
        conv = full_bond(w, self.D, 1, 0, 4, a=self.A, termination=self.TERM) - base
        table = defaultdict(list)
        for matrix, label in ((base, "base"), (conv, "conversion")):
            for row, col in zip(*matrix.nonzero()):
                num, den = float(matrix[row, col]).as_integer_ratio()
                table[pairs[col]].append((pairs[row], fmpq(num, den), label))
        return table

    def _build(self):
        M, SIZE = self.M, self.SIZE
        self.lookup, self.words, self.signature, self.block, self.tagmat = {}, {}, {}, {}, {}
        self.flips = defaultdict(list)
        table = self.transitions()
        for species, data in product(("A", "B"), product(DATA, repeat=M - 1)):
            tag = species, data
            words = [data[:j] + (head,) + data[j:] for head in (species, "X" + species) for j in range(M)]
            self.words[tag] = words
            index = {w: i for i, w in enumerate(words)}
            matrix = fmpq_mat(SIZE, SIZE)
            for col, word in enumerate(words):
                self.lookup[word] = (tag, col)
                padded = ("P",) + word + ("P",)
                for k in range(len(padded) - 1):
                    for dst, coeff, label in table[padded[k:k+2]]:
                        nxt = (padded[:k] + dst + padded[k+2:])[1:-1]
                        if label == "base":
                            matrix[index[nxt], col] += coeff
                        else:
                            self.flips[word].append((nxt, coeff))
            sig = tuple(matrix.entries())
            self.signature[tag] = sig
            self.block[sig] = matrix
            self.tagmat[tag] = matrix
        self._gauge()

    def _gauge(self):
        """The one-carrier graph is a tree with data-independent diagonal, so every block equals
        diag(s) H0 diag(s) for a +-1 vector s (walk gauge). Verified exactly; then a single
        Kronecker-sum inverse serves all block pairs (exact, and much cheaper than per-pair inverses)."""
        SIZE = self.SIZE
        ref = next(iter(self.tagmat.values()))
        H0 = fmpq_mat(SIZE, SIZE)
        for i in range(SIZE):
            for j in range(SIZE):
                v = ref[i, j]
                H0[i, j] = -v if (v < 0) else v
                if i != j:
                    H0[i, j] = -H0[i, j]  # canonical: all off-diagonal entries <= 0
        self.H0 = H0
        self.gauge = {}
        for tag, mat in self.tagmat.items():
            s = [0] * SIZE
            s[0] = 1
            changed = True
            while changed:  # propagate along the tree
                changed = False
                for i in range(SIZE):
                    for j in range(SIZE):
                        if i != j and mat[i, j] and s[i] and not s[j]:
                            s[j] = s[i] * (1 if mat[i, j] == H0[i, j] else -1)
                            changed = True
            assert all(s)
            for i in range(SIZE):
                for j in range(SIZE):
                    assert mat[i, j] == s[i] * s[j] * H0[i, j], "block not gauge-equivalent to H0"
            self.gauge[tag] = s
        self.inv0 = kronecker_sum(H0, H0, SIZE).inv()
        if self.prec:
            self.inv0 = arb_mat(self.inv0)

    @cache
    def block_inverse(self, ls, rs):
        return kronecker_sum(self.block[ls], self.block[rs], self.SIZE).inv()

    def apply_inverse(self, vector, batch=4096):
        """K0^{-1} on a sparse word vector: gauge-transform each (tag_l, tag_r) block to the canonical
        Kronecker sum, then multiply all blocks' right-hand sides by the single inverse in batches."""
        SIZE = self.SIZE
        grouped = defaultdict(dict)
        for (left, right), entries in vector.items():
            tag_l, i = self.lookup[left]
            tag_r, j = self.lookup[right]
            grouped[tag_l, tag_r][SIZE*i + j] = entries
        jobs = []  # (tag_l, tag_r, cols, sg, offset)
        allcols = []
        for (tag_l, tag_r), rows in grouped.items():
            cols = sorted({c for entries in rows.values() for c in entries})
            gl, gr = self.gauge[tag_l], self.gauge[tag_r]
            sg = [gl[i] * gr[j] for i in range(SIZE) for j in range(SIZE)]
            jobs.append((tag_l, tag_r, rows, cols, sg))
            allcols.append(len(cols))
        out = {}
        k0 = 0
        while k0 < len(jobs):
            chunk, width = [], 0
            while k0 < len(jobs) and (not chunk or width + len(jobs[k0][3]) <= batch):
                chunk.append((jobs[k0], width)); width += len(jobs[k0][3]); k0 += 1
            rhs = self.MAT(SIZE ** 2, width)
            for (tag_l, tag_r, rows, cols, sg), off in chunk:
                cidx = {c: off + k for k, c in enumerate(cols)}
                for row, entries in rows.items():
                    for col, value in entries.items():
                        rhs[row, cidx[col]] = value if sg[row] > 0 else -value
            solved = self.inv0 * rhs
            for (tag_l, tag_r, rows, cols, sg), off in chunk:
                for i, left in enumerate(self.words[tag_l]):
                    for j, right in enumerate(self.words[tag_r]):
                        row = SIZE*i + j
                        if sg[row] > 0:
                            entries = {col: solved[row, off + k] for k, col in enumerate(cols) if self.nz(solved[row, off + k])}
                        else:
                            entries = {col: -solved[row, off + k] for k, col in enumerate(cols) if self.nz(solved[row, off + k])}
                        if entries:
                            out[left, right] = entries
        return out

    def convert(self, vector):
        out = defaultdict(lambda: defaultdict(fmpq))
        for (left, right), entries in vector.items():
            for nxt, coeff in self.flips[left]:
                for c, value in entries.items():
                    out[nxt, right][c] += coeff * value
            for nxt, coeff in self.flips[right]:
                for c, value in entries.items():
                    out[left, nxt][c] += coeff * value
        return out

    def sources(self, cols=None):
        N = self.N
        pairs = list(product(LETTERS, repeat=2))
        flanks = list(product(BULK, repeat=2))
        bond = full_bond(float(self.WALK), self.D, 0, 1, 1, a=self.A, termination=self.TERM)
        c = fmpq_mat(len(flanks), len(flanks))
        for col, (left, right) in enumerate(flanks):
            for src in ((left, "P"), ("P", right)):
                local_col = pairs.index(src)
                for local_row in bond[:, local_col].nonzero()[0]:
                    x, y = pairs[local_row]
                    if y == "Q":
                        target = x, right
                    elif x == "Q":
                        target = left, y
                    else:
                        continue
                    c[flanks.index(target), col] += int(bond[local_row, local_col])
        port = -c.transpose() * c
        channels = {p: port[i, 0] for i, p in enumerate(flanks) if port[i, 0]}
        assert channels == {("0", "0"): -2, ("XA", "B"): -1, ("XB", "A"): 1}
        result = defaultdict(dict)
        for col, bits in enumerate(self.BITS):
            if cols is not None and col not in cols:
                continue
            bitword = tuple(map(str, bits))
            for (s, r), coeff in channels.items():
                if s in HEADS:
                    result[("0",) + bitword[:N] + (s,), (r,) + bitword[N:] + ("0",)][col] = coeff
        return result

    def gram(self, left, right):
        """sum_word left[word]^T right[word], grouped by block (tag pair) and done as fmpq_mat products."""
        groups = defaultdict(list)
        for word in left.keys() & right.keys():
            groups[self.lookup[word[0]][0], self.lookup[word[1]][0]].append(word)
        acc = None
        for ws in groups.values():
            lc = sorted({c for wd in ws for c in left[wd]})
            rc = sorted({c for wd in ws for c in right[wd]})
            li, ri = {c: k for k, c in enumerate(lc)}, {c: k for k, c in enumerate(rc)}
            A, B = self.MAT(len(ws), len(lc)), self.MAT(len(ws), len(rc))
            for r, wd in enumerate(ws):
                for c, v in left[wd].items():
                    A[r, li[c]] = v
                for c, v in right[wd].items():
                    B[r, ri[c]] = v
            P = A.transpose() * B
            if acc is None:
                acc = defaultdict(fmpq)
            for a_, i in enumerate(lc):
                for b_, j in enumerate(rc):
                    v = P[a_, b_]
                    if self.nz(v):
                        acc[i, j] += v
        matrix = self.MAT(self.DIM, self.DIM)
        for (i, j), v in (acc or {}).items():
            matrix[i, j] = v
        return matrix

    # ---------------- scalar tree (independent formula for T, k0, k2) -----------------
    def tree_prediction(self):
        N, M, SIZE = self.N, self.M, self.SIZE
        h = fmpq_mat(SIZE, SIZE)
        for i in range(SIZE):
            h[i, i] = self.A + self.D * (i >= M) + self.TERM * (i == M)
        for start, hop in ((0, self.WALK), (M, 1)):
            for j in range(start, start+M-1):
                h[j, j+1] = h[j+1, j] = -hop
        h[0, M] = h[M, 0] = -1
        inv = kronecker_sum(h, h, SIZE).inv()
        source = fmpq_mat(SIZE ** 2, 1)
        source[(SIZE-1)*SIZE, 0] = 1
        x = inv * source
        left = fmpq_mat(SIZE ** 2, M-1)
        right = fmpq_mat(SIZE ** 2, M-1)
        for j, k in product(range(M-1), range(SIZE)):
            left[SIZE*j+k, j] = x[SIZE*j+k, 0]
            right[SIZE*k+j, j] = x[SIZE*k+j, 0]
        both = -2 * left.transpose() * inv * right
        t = fmpq_mat(N, N, [both[i+1, j] for i, j in product(range(N), repeat=2)])
        same = left.transpose() * inv * left + right.transpose() * inv * right
        return t, -2 * x[(SIZE-1)*SIZE, 0], -sum(same[j, j] for j in range(M-1))

    def quadratic_transfer(self, t):
        N, BITS = self.N, self.BITS
        bi = {b: i for i, b in enumerate(BITS)}
        matrix = fmpq_mat(self.DIM, self.DIM)
        for col, bits in enumerate(BITS):
            for i, j in product(range(N), repeat=2):
                k = N+j
                if bits[i] == bits[k]:
                    continue
                dest = list(bits)
                dest[i], dest[k] = dest[k], dest[i]
                matrix[bi[tuple(dest)], col] += (-1)**sum(bits[i+1:k]) * t[i, j]
        return matrix

    # ---------------- full chain -----------------
    def run(self, check=True, log=print, cols=None):
        import time
        t0 = time.time()
        s = self.sources(cols)
        x = self.apply_inverse(s)
        y = self.convert(x)
        z = self.apply_inverse(y)
        log(f"  g2 vectors: |x|={len(x)} |y|={len(y)} |z|={len(z)}  {time.time()-t0:.1f}s")
        out = {}
        if check:
            h0 = -self.gram(s, x)
            h2 = -self.gram(y, z)
            t, k0, k2 = self.tree_prediction()
            I = fmpq_mat(self.DIM, self.DIM)
            for i in range(self.DIM):
                I[i, i] = 1
            assert h0 == k0 * I, "g^0 scalar mismatch"
            assert self.gram(x, y) == fmpq_mat(self.DIM, self.DIM), "odd order nonzero"
            assert h2 == k2 * I + self.quadratic_transfer(t), "g^2 mismatch with tree formula"
            out.update(T=t, k0=k0, k2=k2)
            log(f"  g0,g1,g2 checks passed  {time.time()-t0:.1f}s")
        zz = self.convert(z)
        if check:
            assert self.gram(z, zz) == fmpq_mat(self.DIM, self.DIM), "g^3 nonzero"
        w = self.apply_inverse(zz)
        log(f"  g4 vectors: |zz|={len(zz)} |R zz|={len(w)}  {time.time()-t0:.1f}s")
        out["h4"] = -self.gram(zz, w)
        out["runtime_s"] = time.time() - t0
        return out
