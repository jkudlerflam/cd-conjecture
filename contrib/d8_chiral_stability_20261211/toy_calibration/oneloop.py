"""[heuristic RG] One-loop prediction for the toy (band.py) using fragility.py unchanged."""
import sys, json
import numpy as np
sys.path.insert(0, "/home/user/cd-conjecture/contrib/d8_fragility_20261211/rg")
from fragility import FermiSet
from band import fermi, mismatch

def fermiset(phi, nu, Lambda=None):
    ks, v, eF = fermi(phi, nu)
    return FermiSet(ks, v, Lambda=Lambda), ks, v

def vertex(fs, V1, V2=0.0):
    t = [(V1, (0, 0), (1, 0), (1, 0), (0, 0))]
    if V2:
        t.append((V2, (0, 0), (2, 0), (2, 0), (0, 0)))
    return fs.gamma_from_twobody(t)

def lstar(fs, G, lmax=60.):
    r = fs.flow(G, lmax, threshold=1.0)
    return r["l_end"] if r["reason"] == "strong" else np.inf

if __name__ == "__main__":
    nu = float(sys.argv[1]) if len(sys.argv) > 1 else 0.25
    fs, ks, v = fermiset(0.0, nu)
    print("Lambda default", fs.Lambda, "minsep", fs.min_sep)
    G = vertex(fs, 1.0)
    D = fs.dimless(G)
    procs = fs.quartic_processes(G, tol=1.0)
    for p in procs: print(p)
    print("sextic", fs.sextic_processes(tol=0.3)[:10])
    L, dims = fs.cosine_dims(0.5 * G, [p for p in procs if p['mismatch'] < 1e-9])
    print("dims at V=0.5", [(d['chiral'], d['dim']) for d in dims])
    L, dims = fs.cosine_dims(-0.5 * G, [p for p in procs if p['mismatch'] < 1e-9])
    print("dims at V=-0.5", [(d['chiral'], d['dim']) for d in dims])
    for V in (-2, -1.5, -1, -0.7, -0.5, -0.3, 0.3, 0.5, 0.7, 1, 1.5, 2, 3):
        print(V, lstar(fs, V * G), np.abs(fs.dimless(V*G)).max())
