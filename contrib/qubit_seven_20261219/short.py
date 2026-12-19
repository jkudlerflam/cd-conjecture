"""Range five on qubits for qutrits and range six for four states."""
from itertools import product


class Scheme:
    def __init__(self, d):
        if d == 3:
            self.data = ('00', '10', '11')
            self.sep = '01'
            self.mid = ('0000', '1111')
            self.cost = (5, 5)
            self.double = ()
            self.fixed = ((0, 1, 0), (1, 1, 1), (3, 1, 0))
        elif d == 4:
            self.data = ('00', '01', '10', '11')
            self.sep = '001'
            self.mid = ('10101', '10110', '10111', '11010', '11011', '11110', '11111')
            self.cost = (10, 7, 7, 7, 7, 7, 7)
            self.double = ('010001', '010101', '011101', '101000', '101100', '101110', '110101')
            self.fixed = ((0, 1, 1), (1, 1, 0), (2, 1, 3), (3, 0, 2), (3, 1, 5),
                          (4, 0, 4), (4, 1, 5), (5, 1, 4), (6, 1, 6))
        else:
            raise ValueError("d must equal 3 or 4")
        self.d = d
        self.r = len(self.sep) + 3
        self.words = tuple(x + self.sep for x in self.data)
        self.pairs = tuple(x+self.sep+y for x, y in product(self.data, repeat=2))
        self.left = sorted({u[:-1] for u in self.pairs})
        self.right = sorted({u[1:] for u in self.pairs})
        self.out = [s+f for f in '01' for s in self.mid]
        self.good = set.union(*self.phases(self.r))

    def phases(self, length):
        return [{(x+y)[j:j+length] for x, y in product(self.words, repeat=2)}
                for j in range(self.r-1)]

    def price(self, s):
        return int(s not in self.good) + int(s in self.double)

    def rows(self):
        m = 2*self.d
        for u, v in product(self.pairs, repeat=2):
            row = []
            if u[-1] == v[-1]:
                row.append(m*self.left.index(u[:-1])+self.left.index(v[:-1]))
            if u[0] == v[0]:
                row.append(m*m+m*self.right.index(u[1:])+self.right.index(v[1:]))
            for i, a, t in self.fixed:
                if self.left[i] == u[:-1] and str(a) == v[0]:
                    q = self.out.index(self.mid[t]+u[-1])
                    row.append(2*m*m+m*q+self.right.index(v[1:]))
            yield row

    def certify(self):
        m = self.r-1
        sets = self.phases(m)
        assert sum(map(len, sets)) == len(set.union(*sets))
        assert set(self.double).isdisjoint(self.good)
        assert len(self.left) == len(self.right) == 2*self.d
        assert set(self.left) | set(self.right) <= self.good
        assert set(self.left).isdisjoint(self.right)
        assert len(set(self.mid)) == len(self.mid)
        assert all(s[1:-1] != self.sep and s not in set.union(*sets) for s in self.mid)
        count = 0
        for s, cost in zip(self.mid, self.cost):
            for a, b in product('01', repeat=2):
                for l, r in product(self.words, repeat=2):
                    z = l+a+s+b+self.sep+r
                    assert sum(self.price(z[j:j+self.r]) for j in range(len(z)+1-self.r)) == cost
                    count += 1
        rows = []
        for row in self.rows():
            assert len(set(row)) == len(row)
            rows.append(sum(1 << i for i in row))
        n = self.d**2
        pivots = {}
        for diag in (False, True):
            for i in range(n):
                for j in ([i] if diag else range(i)):
                    v = rows[n*i+j] ^ (0 if diag else rows[n*j+i])
                    while v and v.bit_length() in pivots:
                        v ^= pivots[v.bit_length()]
                    assert v
                    pivots[v.bit_length()] = v
            assert len(pivots) == n*(n+(1 if diag else -1))//2
        print('d', self.d, 'range', self.r, 'phase sizes', list(map(len, sets)),
              'good', len(self.good), 'contexts', count,
              'ranks', n*(n-1)//2, len(pivots))

    def compile(self, bond):
        import numpy as np
        h = np.asarray(bond, complex)
        n, m = self.d**2, 2*self.d
        if h.shape != (n, n) or not np.allclose(h, h.conj().T):
            raise ValueError("Expected a Hermitian d^2 by d^2 matrix.")
        size = 2*m*m + len(self.out)*m
        mat = np.zeros((n*n, size))
        for i, row in enumerate(self.rows()):
            mat[i, row] = 1
        mat = mat.reshape(n, n, size)
        coeff = np.zeros(size, complex)
        for sign, target, unit in [(1, h.real, 1), (-1, h.imag, 1j)]:
            i, j = np.tril_indices(n, k=0 if sign == 1 else -1)
            x, _, rank, _ = np.linalg.lstsq(mat[i, j]+sign*mat[j, i], target[i, j], rcond=None)
            assert rank == len(i)
            coeff += unit*x
        L, R = coeff[:2*m*m].reshape(2, m, m)
        B = coeff[2*m*m:].reshape(len(self.out), m)
        dim = 1 << self.r
        Q = np.diag([float(self.price(format(i, '0%db' % self.r))) for i in range(dim)])
        G = np.zeros_like(Q, complex)
        F = np.zeros_like(G)
        for t, (s, w) in enumerate(zip(self.mid, self.cost)):
            A0 = np.zeros_like(G)
            B0 = np.zeros_like(G)
            for i, a, k in self.fixed:
                if k == t:
                    A0[int(str(a)+s, 2), int(self.left[i], 2)] = 1
            for j, v in enumerate(self.right):
                for f in '01':
                    B0[int(s+f, 2), int(v, 2)] = B[self.out.index(s+f), j]
            G += np.sqrt(w)*(A0-B0)
            F += A0.conj().T @ A0 + B0.conj().T @ B0
        for W, X in ((self.left, L), (self.right, R)):
            inds = [int(s, 2) for s in W]
            F[np.ix_(inds, inds)] += X + X.conj().T
        return Q, G + G.conj().T, F

    def literal_test(self):
        import numpy as np
        rng = np.random.default_rng(20261219)
        n = self.d**2
        X = rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n))
        H = X + X.conj().T
        Q, G, F = self.compile(H)
        assert all(np.allclose(A, A.conj().T) for A in (Q, G, F))
        inds = [int(s, 2) for s in self.pairs]

        def embed(M):
            return np.kron(M, np.eye(2)) + np.kron(np.eye(2), M)

        Y = embed(G)[:, inds]
        assert np.max(abs(Y[inds])) < 1e-12
        effective = embed(F)[np.ix_(inds, inds)].copy()
        for i in np.flatnonzero(np.linalg.norm(Y, axis=1)):
            t = format(i, '0%db' % (self.r+1))[1:-1]
            effective -= np.outer(Y[i].conj(), Y[i])/self.cost[self.mid.index(t)]
        assert np.max(abs(effective-H)) < 1e-10
        print('literal reconstruction error below 1e-10')


if __name__ == '__main__':
    import sys
    for d in (3, 4):
        model = Scheme(d)
        model.certify()
        if '--literal' in sys.argv:
            model.literal_test()
