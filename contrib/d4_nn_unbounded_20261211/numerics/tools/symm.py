"""Find diagonal U(1) charges of a d^2 x d^2 bond: integer vectors q with q_a'+q_b' = q_a+q_b on every nonzero
matrix element.  Returns an integer basis of the conserved charges (excluding the trivial all-ones vector)."""
import numpy as np, itertools, sys


def conserved_charges(h, d, tol=1e-12):
    h = np.asarray(h)
    rows = []
    for o, i in zip(*np.nonzero(np.abs(h) > tol)):
        a2, b2, a, b = o // d, o % d, i // d, i % d
        r = np.zeros(d)
        r[a2] += 1; r[b2] += 1; r[a] -= 1; r[b] -= 1
        if np.any(r):
            rows.append(r)
    if not rows:
        return np.eye(d, dtype=int)
    A = np.array(rows)
    # integer nullspace by brute force over small entries (d <= 4: fine)
    sols = []
    for q in itertools.product(range(-2, 3), repeat=d):
        q = np.array(q)
        if np.all(A @ q == 0) and np.any(q) and not np.all(q == q[0]):
            sols.append(q)
    # independent set (rank), ignoring the trivial constant vector
    basis = []
    M = np.ones((1, d))
    for q in sorted(sols, key=lambda x: (np.abs(x).sum(), tuple(-x))):
        if np.linalg.matrix_rank(np.vstack([M] + [q[None, :]])) > M.shape[0]:
            M = np.vstack([M, q[None, :]]); basis.append(q)
    return np.array(basis, int).reshape(-1, d)


if __name__ == '__main__':
    sys.path.insert(0, '.')
    from edscan import load_model
    h, info = load_model(sys.argv[1])
    print(conserved_charges(h, 4))
