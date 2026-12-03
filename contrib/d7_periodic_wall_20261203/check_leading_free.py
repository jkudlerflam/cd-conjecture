"""Leading-order (coefficient of Db^-2) free-fermion check on a hard-walled segment.

On the two-particle payload sector the order lambda^2 g^2 effective Hamiltonian must equal
the free-fermion bilinear built from the one-body matrix eps (Jordan-Wigner signs
included).  The order-g^0 energy is payload independent at this order (no charge in P), so
only the g^2 bilinear is tested.
Usage: python3 check_leading_free.py n K"""
import itertools, json, os, sys, time
import numpy as np
from wallseg import Segment, free_fermion_prediction

HERE = os.path.dirname(os.path.abspath(__file__))
n, K = int(sys.argv[1]), int(sys.argv[2])
t0 = time.time()
L = Segment(n, K, "hard", "leading").factor()
eps, e0 = L.one_body()
pairs = [frozenset(c) for c in itertools.combinations(range(L.nbits), 2)]
H2 = L.heff(pairs, pairs)
pred = free_fermion_prediction(eps, e0, pairs)
out = dict(n=n, K=K, P_states=L.N, one_body_max=float(abs(eps).max()),
           two_particle_free_fermion_rel_dev=float(abs(H2 - pred).max() / abs(eps).max()),
           seconds=round(time.time() - t0, 1))
print(json.dumps(out))
json.dump(out, open(os.path.join(HERE, "data", "leading_free_fermion_n%d_K%d.json" % (n, K)), "w"), indent=1)
