import sys; sys.dont_write_bytecode=True
from ed_proxy import *
kfs = [0.388825241685, 1.570796327806, 2.752767414022]; t = hoppings(kfs)
for L in (12, 16, 20, 24):
    e = E0(L, L//2, t, 1.0, 6)
    print("L=%d lowest-6 minus E0:" % L, np.round(e-e[0], 4), flush=True)
