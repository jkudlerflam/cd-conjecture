"""Ball check for the low-multiplicity fits in shared_fits.json."""
import json
from pathlib import Path
from itertools import product
import numpy as np
from flint import arb

from cheb import ball_pair
from reciprocal import as_ball, sq
from shared_fit import samples, jobs
from all_speeds import bracket


def one(L, average, frame, speeds):
    u, v = as_ball(speeds)
    assert u>0 and v>0
    F = as_ball(frame)
    s, t = (u+v)/2, (u-v)/(u+v)
    C = ball_pair(L,t,average)
    A = ball_pair(L,t,average,arms=True)
    J = ball_pair(L,t,average,flux=True)
    assert all(z.contains(0) for z in (A[:9]-C[:9]).flat)
    def evaluate(d):
        return F@d[:,[0,2,3,1]].reshape(-1,2,2)@F.T
    return [evaluate(C[:9]),evaluate(A[9:]),evaluate(C[9:])*s,evaluate(J[9:])*(s*s)]


def certify(keys, lists, sol):
    n = len(sol["F"])
    score = arb(0)
    flux = {signs:arb(0) for signs in product((1,-1),repeat=n)}
    for key in keys:
        L,avg,y = samples(key)
        pred = [one(L,avg,F,x) for F,x in zip(sol["F"],sol["speeds"],strict=True)]
        for name,rows,obs in zip("CAHF",zip(*pred),y,strict=True):
            T = as_ball(obs)
            weight = 1/(sq(T)*len(keys))
            if name in lists:
                score += sq(sum(rows)-T)*weight/len(lists)
            if name=="F":
                for signs in flux:
                    flux[signs] += sq(sum(z*i for z,i in zip(rows,signs))-T)*weight
    err = score.sqrt()
    assert abs(err-arb(sol["error"])) < arb("2e-8")
    lo = min(z.sqrt() for z in flux.values())
    assert all(x.sqrt() >= arb(float(lo)-1.e-9) for x in flux.values())
    return err,lo


if __name__ == "__main__":
    fits = json.loads(Path("shared_fits.json").read_text())
    for label,(keys,lists,n,variant) in jobs():
        if variant=="balanced":
            continue
        score, best = certify(keys,lists,fits[label])
        print(label,bracket(score,score),bracket(best,best),flush=True)
