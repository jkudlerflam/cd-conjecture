"""staggered_example.py — counterexample to the period-1 'abelian rank' conjecture (adversary CS3), and the
literal bond behind it.  Claude Opus 5.5 for Sal Pace, 2026-12-11.

Bond (letters 0 = vacuum, 1, 2, 3; any nonzero amplitudes inside each class, any diagonal energies):
  classes {10, 02}, {20, 01}, {30, 03}, {13, 32}, {31, 23}, {11, 22}
i.e. a particle 1 hopping right becomes 2 and vice versa (pi = (12)), 3 hops freely, 1/2 pass 3 with the same
letter change, and the pair 11 <-> 22 exchanges a '1 on even' with a '1 on odd'.
Species: A = (1 on even or 2 on odd), B = (1 on odd or 2 on even), C = 3.  Each move conserves N_A, N_B, N_C
[proved: check each class].  Period-1 abelianised content: A and B both count as 'one letter of {1,2}' (relation
10 ~ 02 identifies e1 = e2 modulo the vacuum), so the period-1 rank of the 3 labels is 2 < 3, yet the three labels
are mobile, pass pairwise, and every <= 3-object content is its own Krylov sector (OBC L = 8-10, even PBC; odd rings
identify A and B, as they must).  Labels are even-length words '10' (A), '01' (B), '30' (C)."""
import numpy as np
from verify_uf import verify, abelian_rank

I = lambda s: int(s, 4)
rep = np.arange(16)
for cl in (('10', '02'), ('20', '01'), ('30', '03'), ('13', '32'), ('31', '23'), ('11', '22')):
    m = min(I(c) for c in cl)
    for c in cl:
        rep[I(c)] = m
if __name__ == '__main__':
    S = ['10', '01', '30']
    print('period-1 abelian rank of labels', S, ':', abelian_rank(list(rep), S))
    for r in verify(list(rep), S, [8, 9, 10, 11, 12], kmax=3):
        print(r)
