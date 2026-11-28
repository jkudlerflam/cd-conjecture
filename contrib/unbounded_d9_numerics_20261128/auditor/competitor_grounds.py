"""Independent finite-L=6 competitors omitted by the even-code comparison.

All reported energies include one common family-n=2 head coefficient.
This is a bounded IAS follow-up, not an exhaustive full-chain proof.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import argparse
import itertools
import json
from pathlib import Path
import time
import numpy as np
import scipy.linalg as la
import scipy.sparse.linalg as sla
from independent_audit import Q, parameters, clock, assemble


def all_states(m, cells, parity):
    local = []
    for bits in itertools.product((0, 1), repeat=m):
        for j in range(m+1):
            for head in range(4, 9):
                local.append((tuple(bits[:j])+(head,)+tuple(2+b for b in bits[j:]),
                              head, j, bits))
    states = []
    for parts in itertools.product(local, repeat=cells):
        if parity is not None and sum(x[1] != 4 for x in parts) % 2 != parity:
            continue
        states.append((sum((x[0] for x in parts), ()), tuple(x[1] for x in parts),
                       tuple(x[2] for x in parts), sum((x[3] for x in parts), ())))
    return states


def charge_minima(H, states):
    charges = np.array([sum(Q[list(s[0])]) for s in states])
    rows = []
    for charge in sorted(set(charges)):
        inds = np.flatnonzero(charges == charge)
        block = H[inds][:, inds].toarray()
        e, U = la.eigh(block, subset_by_index=(0, 0), driver="evr")
        rows.append(dict(charge=int(charge), dimension=len(inds), energy=float(e[0]),
                         residual=float(la.norm(block@U[:, 0]-e[0]*U[:, 0]))))
    return dict(minimum=min(x["energy"] for x in rows), charge_blocks=rows,
                max_residual=max(x["residual"] for x in rows))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--lambdas", default=".1,.05")
    args = parser.parse_args()
    start = time.monotonic()
    p = parameters(2)
    p.update(q=.5, w=.8, D=1., Delta=.5, g=.1, td=.01)
    ev2 = clock(2, p["q"])[0]
    nu = 1+p["q"]**2-4*(ev2+1+p["q"]**2)
    p["nu_head"] = nu
    lambdas = tuple(map(float, args.lambdas.split(",")))
    out = dict(scope="Exact specific L=6 sector competitors; not exhaustive ground-sector selection",
               family_index=2, physical_length=6, physical_dimension=9,
               nu_head=nu, chi=2.5e-9, common_parameters=p,
               all_R0_headless_energy=0., sectors=[])
    for m, cells, parity, label in ((2, 2, 1, "selected tiling, omitted odd charged parity"),
                                     (1, 3, 1, "wrong length tiling, omitted odd charged parity"),
                                     (5, 1, None, "one length-six cell, all head types and payloads")):
        states = all_states(m, cells, parity)
        H0 = assemble(states, dict(p, lam=0., hL=0.), ring=True)
        V = assemble(states, dict(p, lam=1., hL=0.), ring=True)-H0
        rows = []
        for lam in lambdas:
            hL = lam*lam*2.5e-9
            H = assemble(states, dict(p, lam=lam, hL=hL), ring=True)
            result = charge_minima(H, states)
            result.update(lam=lam, hL=hL)
            if cells == 1:
                result["vacuum_all_zero_energy"] = nu+clock(m, p["q"])[0]
                result["charged_minimum"] = min(x["energy"] for x in result["charge_blocks"]
                                                 if x["charge"] % 2)
            rows.append(result)
        out["sectors"].append(dict(local_data_bits=m, cells=cells, parity=parity,
                                   label=label, physical_states=len(states),
                                   full_port_norm_frobenius=float(sla.norm(V)), rows=rows))
        print(label, len(states), "states checked", flush=True)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(out, indent=2)+"\n")
    out["runtime_seconds"] = time.monotonic()-start
    args.output.write_text(json.dumps(out, indent=2)+"\n")
    print("competitor audit complete", out["runtime_seconds"], flush=True)


if __name__ == "__main__":
    main()
