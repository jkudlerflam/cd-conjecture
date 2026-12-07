"""Exact two-cell word contraction and comparison with the scalar-tree formula."""

import argparse
from collections import defaultdict
from functools import cache
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

from flint import fmpq, fmpq_mat, nmod_mat, nmod_poly

WALL_DIR = Path(__file__).resolve().parent.parent / "d8_wall_band_20261204"
sys.path.insert(0, str(WALL_DIR))
sys.path.insert(0, str(WALL_DIR / "chirality"))
from bond import BULK, CHARGE, DATA, HEADS, LETTERS, WALL, full_bond
from certify_chiral import chiral_bond

N, M, A, D, WALK, TERMINATION = 2, 4, 4, 64, fmpq(1, 2), 1
SIZE = 2 * M
BITS = list(product((0, 1), repeat=2 * N))
DIM = len(BITS)
U_RATIO, BETA = fmpq(1, 10 ** 6), fmpq(101, 100)


def transitions():
    # Every matrix entry at these parameters is exactly representable in binary.
    pairs = list(product(LETTERS, repeat=2))
    base = full_bond(float(WALK), D, 0, 0, 4, a=A, termination=TERMINATION)
    conv = full_bond(float(WALK), D, 1, 0, 4, a=A, termination=TERMINATION) - base
    table = defaultdict(list)
    for matrix, label in ((base, "base"), (conv, "conversion")):
        for row, col in zip(*matrix.nonzero()):
            num, den = float(matrix[row, col]).as_integer_ratio()
            table[pairs[col]].append((pairs[row], fmpq(num, den), label))
    return table


class PhysicalWords:
    """Invert literal signed walk blocks at fixed species and ordered data."""

    def __init__(self):
        self.lookup = {}
        self.words = {}
        self.block = {}
        self.signature = {}
        self.flips = defaultdict(list)
        table = transitions()
        for species, data in product(("A", "B"), product(DATA, repeat=M - 1)):
            tag = species, data
            words = [data[:j] + (head,) + data[j:] for head in (species, "X" + species)
                     for j in range(M)]
            self.words[tag] = words
            matrix = fmpq_mat(SIZE, SIZE)
            for col, word in enumerate(words):
                self.lookup[word] = (tag, col)
                padded = ("P",) + word + ("P",)
                for k in range(len(padded) - 1):
                    for dst, coeff, label in table[padded[k:k+2]]:
                        nxt = (padded[:k] + dst + padded[k+2:])[1:-1]
                        if label == "base":
                            matrix[words.index(nxt), col] += coeff
                        else:
                            assert label == "conversion"
                            self.flips[word].append((nxt, coeff))
            signature = tuple(matrix.entries())
            self.signature[tag] = signature
            self.block[signature] = matrix

    @cache
    def block_inverse(self, left_signature, right_signature):
        return kronecker_sum(self.block[left_signature], self.block[right_signature]).inv()

    def apply_inverse(self, vector):
        grouped = defaultdict(dict)
        for (left, right), entries in vector.items():
            tag_l, i = self.lookup[left]
            tag_r, j = self.lookup[right]
            grouped[tag_l, tag_r][SIZE*i + j] = entries
        out = {}
        for (tag_l, tag_r), rows in grouped.items():
            cols = sorted({c for entries in rows.values() for c in entries})
            rhs = fmpq_mat(SIZE ** 2, len(cols))
            for row, entries in rows.items():
                for col, value in entries.items():
                    rhs[row, cols.index(col)] = value
            inv = self.block_inverse(self.signature[tag_l], self.signature[tag_r])
            solved = inv * rhs
            for i, left in enumerate(self.words[tag_l]):
                for j, right in enumerate(self.words[tag_r]):
                    row = SIZE*i + j
                    entries = {col: solved[row, k] for k, col in enumerate(cols)
                               if solved[row, k]}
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


def kronecker_sum(left, right):
    result = fmpq_mat(SIZE ** 2, SIZE ** 2)
    for i, j, k in product(range(SIZE), repeat=3):
        result[SIZE*i+j, SIZE*k+j] += left[i, k]
        result[SIZE*i+j, SIZE*i+k] += right[j, k]
    return result


def sources():
    pairs = list(product(LETTERS, repeat=2))
    flanks = list(product(BULK, repeat=2))
    bond = full_bond(float(WALK), D, 0, 1, 1, a=A, termination=TERMINATION)
    c = fmpq_mat(len(flanks), len(flanks))
    for col, (left, right) in enumerate(flanks):
        for src in ((left, "P"), ("P", right)):
            local_col = pairs.index(src)
            for local_row in bond[:,local_col].nonzero()[0]:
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
    for col, bits in enumerate(BITS):
        bitword = tuple(map(str, bits))
        for (s, r), coeff in channels.items():
            if s in HEADS:
                left = ("0",) + bitword[:N] + (s,)
                right = (r,) + bitword[N:] + ("0",)
                result[left, right][col] = coeff
    return result


def gram(left, right):
    matrix = fmpq_mat(DIM, DIM)
    for word in left.keys() & right.keys():
        for i, a in left[word].items():
            for j, b in right[word].items():
                matrix[i, j] += a*b
    return matrix


def tree_prediction():
    h = fmpq_mat(SIZE, SIZE)
    for i in range(SIZE):
        h[i, i] = A + D * (i >= M) + TERMINATION * (i == M)
    for start, hop in ((0, WALK), (M, 1)):
        for j in range(start, start+M-1):
            h[j, j+1] = h[j+1, j] = -hop
    h[0, M] = h[M, 0] = -1
    inv = kronecker_sum(h, h).inv()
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
    scalar0 = -2 * x[(SIZE-1)*SIZE, 0]
    scalar2 = -sum(same[j, j] for j in range(M-1))
    return t, scalar0, scalar2


def ident(size):
    matrix = fmpq_mat(size, size)
    for i in range(size):
        matrix[i, i] = 1
    return matrix


def quadratic_transfer(t):
    matrix = fmpq_mat(DIM, DIM)
    for col, bits in enumerate(BITS):
        for i, j in product(range(N), repeat=2):
            k = N+j
            if bits[i] == bits[k]:
                continue
            dest = list(bits)
            dest[i], dest[k] = dest[k], dest[i]
            matrix[BITS.index(tuple(dest)), col] += (-1)**sum(bits[i+1:k]) * t[i, j]
    return matrix


def physical_controls():
    # On all-data matrix elements these dyadic test weights are represented exactly.
    orbitals = list(product(LETTERS, repeat=2))
    h = chiral_bond(float(WALK), D, 1, 1, 4, 1, 1, TERMINATION)
    bare = chiral_bond(float(WALK), D, 1, 1, 4, 0, 0, TERMINATION)
    for i, j in zip(*h.nonzero()):
        src, dst = orbitals[j], orbitals[i]
        assert sum(map(CHARGE.get, src)) == sum(map(CHARGE.get, dst))
        assert tuple(x in WALL for x in src) == tuple(x in WALL for x in dst)
    diff = h - bare
    real, imag = fmpq_mat(DIM, DIM), fmpq_mat(DIM, DIM)
    for col, bits in enumerate(BITS):
        for cell in range(2):
            start = cell * N
            word = ("P", "0") + tuple(map(str, bits[start:start+N])) + ("0", "P")
            for k in range(len(word)-1):
                j = orbitals.index(word[k:k+2])
                for i in diff[:, j].nonzero()[0]:
                    dest = word[:k] + orbitals[i] + word[k+2:]
                    if (dest[1], dest[-2]) != ("0", "0"):
                        continue
                    row = BITS.index(bits[:start] + tuple(map(int, dest[2:-2])) + bits[start+N:])
                    real[row, col] += fmpq(int(2*diff[i, j].real), 2)
                    imag[row, col] += int(diff[i, j].imag)
    for col, bits in enumerate(BITS):
        assert real[col, col] == sum(bits)
        for row, dest in enumerate(BITS):
            swaps = 0
            for i in (0, N):
                if bits[i] != bits[i+1] and dest == bits[:i]+(bits[i+1],bits[i])+bits[i+2:]:
                    swaps += bits[i+1] - bits[i]
            assert imag[row, col] == swaps
            assert row == col or real[row, col] == 0
    return real, imag


def matrix_hash(real, imag):
    encoded = "\n".join(f"{r},{s}" for r, s in zip(real.entries(), imag.entries()))
    return sha256(encoded.encode("ascii")).hexdigest()


def phase_check(t):
    """Exact endpoint signs and squarefreeness of all ten root products mod 1009."""
    scale = abs(t[0, 0])
    b, u, chi = t / scale, U_RATIO, BETA * U_RATIO
    endpoint = []
    for z in (1, -1):
        first, last = 2*z*b[0, 0] + u, 2*z*b[1, 1] + u
        det = first*last - (b[0, 1]+b[1, 0])**2 - chi**2
        assert first*z < 0 and det > 0
        endpoint.append([-z, -z])
    p = 1009
    i_mod = next(x for x in range(p) if x*x % p == p-1)

    def mod(q):
        return int(q.numerator) * pow(int(q.denominator), -1, p) % p

    entries = {}
    for r, s in product(range(N), repeat=2):
        skew = (s > r) - (s < r)
        middle = mod(u) * (r == s) + i_mod * mod(chi) * skew
        entries[r, s] = nmod_poly([mod(b[s,r]), middle, mod(b[r,s])], p)
    poly = entries[0,0]*entries[1,1] - entries[0,1]*entries[1,0]
    poly /= int(poly[4])
    roots = nmod_mat(4, 4, p)
    for j in range(4):
        if j+1 < 4:
            roots[j+1, j] = 1
        roots[j, 3] = -int(poly[j])
    assert roots.charpoly() == poly
    pairs = [(i,j) for i in range(4) for j in range(i,4)]
    symmetric = nmod_mat(len(pairs), len(pairs), p)
    for col, (i,j) in enumerate(pairs):
        for r, s in product(range(4), repeat=2):
            row = pairs.index(tuple(sorted((r,s))))
            symmetric[row, col] += roots[r, i]*roots[s, j]
    products = symmetric.charpoly()
    assert products.degree() == 10 and products.gcd(products.derivative()).is_one()
    return {"endpoint_eigenvalue_signs_at_0_pi": endpoint, "simple_fermi_points": 4,
            "distinct_unordered_phase_products": 10, "prime": p, "i_mod_prime": i_mod,
            "monic_phase_low_to_high": [int(x) for x in poly.coeffs()],
            "product_polynomial_low_to_high": [int(x) for x in products.coeffs()]}


def check():
    words = PhysicalWords()
    s = sources()
    x = words.apply_inverse(s)
    y = words.convert(x)
    z = words.apply_inverse(y)
    h0, h1, h2 = -gram(s, x), gram(x, y), -gram(y, z)
    t, scalar0, scalar2 = tree_prediction()
    assert h0 == scalar0 * ident(DIM)
    assert h1 == fmpq_mat(DIM, DIM)
    assert h2 == scalar2 * ident(DIM) + quadratic_transfer(t)
    zz = words.convert(z)
    assert gram(z, zz) == fmpq_mat(DIM, DIM)
    h4 = -gram(zz, words.apply_inverse(zz))
    selected = ("1010", "1000", "0010", "0000")
    indices = [BITS.index(tuple(map(int, bits))) for bits in selected]
    a, b, c, d = (h4[i, i] for i in indices)
    connected = a - b - c + d
    residue = int(connected.numerator) * pow(int(connected.denominator), -1, 1009) % 1009
    assert residue == 851 and connected > 0
    field, exchange = physical_controls()
    u = U_RATIO * abs(t[0, 0])
    chi = BETA * u
    return {"n": N, "a": A, "D": D, "walk": str(WALK), "left_termination": TERMINATION,
            "u_over_abs_T00": str(U_RATIO), "chi_over_u": str(BETA),
            "charge_per_letter": CHARGE, "bits_in_lexicographic_order": "left_0 left_1 right_0 right_1",
            "pinned_code_dimension": DIM, "full_pair_space_dimension": len(words.lookup)**2,
            "exact_coefficients_compared_per_order": DIM**2, "scalar_g0": str(scalar0),
            "scalar_g2": str(scalar2),
            "T": [[str(t[i, j]) for j in range(N)] for i in range(N)],
            "g2_matrix_with_two_cells_controls_sha256": matrix_hash(h2+u*field, chi*exchange),
            "g4_connected_diagonal": {
                "states_with_signs_plus_minus_minus_plus": list(selected),
                "value": str(connected), "residue_mod_1009": residue},
            "leading_band": phase_check(t)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = json.dumps(check(), indent=2) + "\n"
    if args.output:
        args.output.write_text(result)
    else:
        print(result, end="")
