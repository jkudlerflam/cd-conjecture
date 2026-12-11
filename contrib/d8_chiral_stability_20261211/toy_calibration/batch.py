"""Run toy iDMRG on a list of (phi, V) points with a process pool; one json per point in data/.
Usage: python batch.py NPROC chis phi1:V1,V2,... phi2:V..."""
import sys, os, json
os.environ["OMP_NUM_THREADS"] = "1"
from multiprocessing import Pool


def one(a):
    phi, V, chis = a
    fn = f"data/idmrg_phi{phi:.3f}_V{V:+.2f}.json"
    if os.path.exists(fn):
        return fn
    from toy_dmrg import run
    res = run(phi, V, 0.25, chis=chis)
    json.dump(dict(phi=phi, V=V, nu=0.25, Lu=8, runs=res), open(fn, "w"))
    return fn


if __name__ == "__main__":
    n = int(sys.argv[1]); chis = [int(c) for c in sys.argv[2].split(",")]
    jobs = []
    for spec in sys.argv[3:]:
        p, Vs = spec.split(":")
        jobs += [(float(p), float(V), chis) for V in Vs.split(",")]
    with Pool(n) as P:
        for fn in P.imap_unordered(one, jobs):
            print("done", fn, flush=True)
