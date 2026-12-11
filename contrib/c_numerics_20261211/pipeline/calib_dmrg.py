"""DMRG calibration runs (tenpy 1.1.1) for cfit: XXZ (c=1), SU(3) ULS (c=2), two decoupled XX chains
with unequal velocities (c=2), and iDMRG finite-entanglement scaling.

Usage:  OMP_NUM_THREADS=1 python3 calib_dmrg.py JOB [JOB ...]
JOB in: xxz uls ladder ixxz iuls iladder.   Output: data/dmrg_<job>.json
"""
import json
import os
import sys
import time

import numpy as np
from tenpy.algorithms import dmrg
from tenpy.models.lattice import Chain, Ladder
from tenpy.models.model import CouplingMPOModel
from tenpy.models.xxz_chain import XXZChain
from tenpy.networks.mps import MPS
from tenpy.networks.site import SpinHalfSite, SpinSite
import tenpy

tenpy.tools.misc.setup_logging(to_stdout=None)
HERE = os.path.dirname(os.path.abspath(__file__))
os.makedirs(os.path.join(HERE, "data"), exist_ok=True)


def _dump(job, out):
    with open(os.path.join(HERE, "data", f"dmrg_{job}.json"), "w") as f:
        json.dump(out, f)


class ULSChain(CouplingMPOModel):
    """H = sum_i P_{i,i+1} (swap of C^3 x C^3), SU(3) Uimin-Lai-Sutherland, conserve Sz of the spin-1 rep."""

    def init_sites(self, p):
        s = SpinSite(S=1.0, conserve="Sz")
        for a in range(3):
            for b in range(3):
                E = np.zeros((3, 3)); E[a, b] = 1.0
                s.add_op(f"E{a}{b}", E)
        return s

    def init_lattice(self, p):
        return Chain(p.get("L", 8), self.init_sites(p), bc=p.get("bc", "open"),
                     bc_MPS=p.get("bc_MPS", "finite"))

    def init_terms(self, p):
        for a in range(3):
            for b in range(3):
                self.add_coupling(1.0, 0, f"E{a}{b}", 0, f"E{b}{a}", 1)


class XXLadder(CouplingMPOModel):
    """Two decoupled XX chains on the legs of a ladder: J_A (S+S- + h.c.)/2 on leg 0, J_B on leg 1."""

    def init_lattice(self, p):
        s = SpinHalfSite(conserve="Sz")
        return Ladder(p.get("L", 8), s, bc=p.get("bc", "open"), bc_MPS=p.get("bc_MPS", "finite"))

    def init_terms(self, p):
        for leg, J in ((0, p.get("JA", 1.0)), (1, p.get("JB", 1.0))):
            self.add_coupling(0.5 * J, leg, "Sp", leg, "Sm", 1, plus_hc=True)
            self.add_coupling(p.get("Delta", 0.0) * J, leg, "Sz", leg, "Sz", 1)


def run_finite(M, init, chi, sweeps=40, extra=None):
    psi = MPS.from_product_state(M.lat.mps_sites(), init, bc="finite")
    params = dict(mixer=True, max_E_err=1e-11, max_S_err=1e-7, min_sweeps=6, max_sweeps=sweeps,
                  trunc_params=dict(chi_max=chi, svd_min=1e-10))
    if extra:
        params.update(extra)
    t = time.time()
    info = dmrg.run(psi, M, params)
    return psi, info["E"], time.time() - t


def run_inf(M, init, chi, psi=None):
    if psi is None:
        psi = MPS.from_product_state(M.lat.mps_sites(), init, bc="infinite")
    params = dict(mixer=True, max_E_err=1e-12, max_S_err=1e-7, min_sweeps=10, max_sweeps=60,
                  trunc_params=dict(chi_max=chi, svd_min=1e-12))
    info = dmrg.run(psi, M, params)
    return psi, info["E"]


def job_xxz(out):
    for Delta in (0.0, 0.5, 1.0):
        for L in (16, 32, 64, 128):
            M = XXZChain(dict(L=L, Jxx=1.0, Jz=Delta, hz=0.0, bc_MPS="finite"))
            psi, E, dt = run_finite(M, ["up", "down"] * (L // 2), chi=256 if L < 128 else 320)
            out.append(dict(model="xxz", Delta=Delta, L=L, E0=E, S=list(psi.entanglement_entropy()),
                            chi=max(psi.chi), time=dt))
            print("xxz", Delta, L, E, max(psi.chi), round(dt, 1), flush=True)


def job_uls(out):
    for L in (12, 18, 24, 36, 48):
        M = ULSChain(dict(L=L))
        init = (["up", "0.0", "down"] * L)[:L]
        psi, E, dt = run_finite(M, init, chi={12: 150, 18: 200, 24: 250, 36: 300, 48: 400, 72: 450}[L], sweeps=30)
        out.append(dict(model="uls", L=L, E0=E, S=list(psi.entanglement_entropy()), chi=max(psi.chi), time=dt))
        print("uls", L, E, max(psi.chi), round(dt, 1), flush=True)
        _dump("uls", out)


def job_xxzE(out):
    """More sizes at modest chi for the open-chain Casimir fit (energies converge fast in chi)."""
    for Delta in (0.0, 0.5, 1.0):
        for L in range(24, 97, 8):
            M = XXZChain(dict(L=L, Jxx=1.0, Jz=Delta, hz=0.0, bc_MPS="finite"))
            psi, E, dt = run_finite(M, ["up", "down"] * (L // 2), chi=160)
            out.append(dict(model="xxzE", Delta=Delta, L=L, E0=E, S=list(psi.entanglement_entropy()),
                            chi=max(psi.chi), time=dt))
            print("xxzE", Delta, L, E, max(psi.chi), round(dt, 1), flush=True)
            _dump("xxzE", out)


def job_ladder(out):
    for JB in (0.01, 0.1):
        for L in (16, 24, 32):
            M = XXLadder(dict(L=L, JA=1.0, JB=JB))
            init = (["up", "down", "down", "up"] * L)[: 2 * L]
            psi, E, dt = run_finite(M, init, chi=160, sweeps=30)
            S = psi.entanglement_entropy()
            out.append(dict(model="ladder", JB=JB, L=L, E0=E, S=list(S), chi=max(psi.chi), time=dt))
            print("ladder", JB, L, E, S[L - 1], max(psi.chi), round(dt, 1), flush=True)
            _dump("ladder", out)


def job_inf(out, which):
    if which == "ixxz":
        M = XXZChain(dict(L=2, Jxx=1.0, Jz=0.5, hz=0.0, bc_MPS="infinite"))
        init, chis = ["up", "down"], (8, 12, 16, 24, 32, 48, 64, 96, 128)
    elif which == "iuls":
        M = ULSChain(dict(L=3, bc_MPS="infinite", bc="periodic"))
        init, chis = ["up", "0.0", "down"], (12, 18, 24, 36, 48, 72, 96, 144, 192)
    else:
        M = XXLadder(dict(L=2, JA=1.0, JB=0.1, bc_MPS="infinite", bc="periodic"))
        init, chis = ["up", "down", "down", "up"], (8, 16, 24, 32, 48, 64, 96, 128)
    psi = None
    for chi in chis:
        t = time.time()
        psi, E = run_inf(M, init, chi, psi)
        xi = psi.correlation_length()
        S = psi.entanglement_entropy()
        out.append(dict(model=which, chi=chi, E=E, xi=float(xi), S=list(S), time=time.time() - t))
        print(which, chi, E, xi, S, round(time.time() - t, 1), flush=True)


if __name__ == "__main__":
    for job in sys.argv[1:]:
        out = []
        try:
            if job == "xxzE":
                job_xxzE(out)
            elif job == "xxz":
                job_xxz(out)
            elif job == "uls":
                job_uls(out)
            elif job == "ladder":
                job_ladder(out)
            else:
                job_inf(out, job)
        finally:
            with open(os.path.join(HERE, "data", f"dmrg_{job}.json"), "w") as f:
                json.dump(out, f)
