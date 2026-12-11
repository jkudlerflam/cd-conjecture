"""Own ring check of manybody summary_table rows: gap = E(4,2) - E(3,3), N = 6, L = 10 + (s-1)*6, ring."""
from rods_own import energy
for s, U in [(1, 4.0), (2, 4.0), (2, 1.0), (3, 2.0)]:
    L = 10 + (s-1)*6
    e33 = energy(L, 3, 3, s, U, 0.0, pbc=True)[0]; e42 = energy(L, 4, 2, s, U, 0.0, pbc=True)[0]
    e60 = energy(L, 6, 0, s, U, 0.0, pbc=True)[0]; e51 = energy(L, 5, 1, s, U, 0.0, pbc=True)[0]
    print(f's={s} U={U} L={L}: gap={e42-e33:.4f}  dEc1={e60-e51:.4f}', flush=True)
