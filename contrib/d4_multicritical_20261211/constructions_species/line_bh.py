"""Along U=2 (truncated Bose-Hubbard), scan V across the collapse line: e_n - e_1 and n-cluster bandwidths."""
import numpy as np, sys
from fb import bond, basis, disp
L = int(sys.argv[1]) if len(sys.argv) > 1 else 16
U = 2.0
for V in np.arange(-1.6, -0.79, 0.1):
    h = bond(U2=U, U3=3 * U, V=V)
    E = [basis(L, n).levels(h, 0, 1)[0] for n in range(1, 8)]
    Epi = [basis(L, n).levels(h, L // 2, 1)[0] for n in range(1, 8)]
    e = np.array(E) / np.arange(1, 8)
    print(f'V={V:5.2f} e_n-e_1:', ' '.join(f'{x:+.3f}' for x in e - e[0]), ' W_n=E(pi)-E(0):', ' '.join(f'{a-b:.3f}' for a, b in zip(Epi, E)))
