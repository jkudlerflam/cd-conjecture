import sys, numpy as np
z = np.load(sys.argv[1]); Us, Vs, E = z['Us'], z['Vs'], z['E']
NMAX = E.shape[2] - 1
W = float(sys.argv[2]) if len(sys.argv) > 2 else 0.05
print('U\\V', ' '.join(f'{v:5.2f}' for v in Vs))
for i, U in enumerate(Us):
    row = []
    for j, V in enumerate(Vs):
        e = E[i, j, 1:] / np.arange(1, NMAX + 1)
        bound = [n for n in range(2, NMAX + 1) if E[i, j, n] < min(E[i, j, m] + E[i, j, n - m] for m in range(1, n)) - 1e-3]
        nstar = np.argmin(e) + 1
        nwin = np.sum(e < e.min() + W)
        row.append(f'{nstar}{"*" if nstar==NMAX else " "}/{nwin}')
    print(f'{U:5.1f}', ' '.join(f'{r:>5}' for r in row))
