"""iDMRG finite-entanglement scaling with Z2^3 flavour parities conserved.
python fes.py MODEL key=val ... chis=32,64,...   MODEL: tfv (rot frame, 2-site periodic bonds) | su4
prints a json line per chi and a final fit;  c = 6 dS/dln xi."""
import os, sys, json, time, warnings
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np
import logging; logging.getLogger('tenpy').setLevel(logging.ERROR); warnings.filterwarnings('ignore')
from tenpy.networks.site import Site
from tenpy.networks.mps import MPS
from tenpy.linalg import np_conserved as npc
from tenpy.models.lattice import Chain
from tenpy.models.model import CouplingModel, MPOModel
from tenpy.algorithms import dmrg
from tfv import bond, rot, su4, QPAR, D

class BM(CouplingModel, MPOModel):
    def __init__(self, bonds, cell, real):
        leg = npc.LegCharge.from_qflat(npc.ChargeInfo([2, 2, 2]), QPAR)
        ops = {}
        terms = []
        for j, h in enumerate(bonds):
            T = np.asarray(h).reshape(D, D, D, D)
            for a2 in range(D):
                for a in range(D):
                    Bm = T[a2, :, a, :]
                    if np.abs(Bm).max() < 1e-13: continue
                    Em = np.zeros((D, D)); Em[a2, a] = 1
                    ops[f'E{a2}{a}'] = Em
                    nm = f'B{j}_{a2}{a}'
                    ops[nm] = Bm.real if real else Bm
                    terms.append((j, f'E{a2}{a}', nm))
        site = Site(leg, [str(i) for i in range(D)], sort_charge=False, **ops)
        self.site = site
        lat = Chain(cell, site, bc='periodic', bc_MPS='infinite')
        CouplingModel.__init__(self, lat)
        nb = len(bonds)
        for i in range(cell):
            for (j, o1, o2) in terms:
                if j == i % nb:
                    self.add_coupling_term(1.0, i, i + 1, o1, o2)
        MPOModel.__init__(self, lat, self.calc_H_MPO())

def main():
    name = sys.argv[1]
    kw = dict(a.split('=') for a in sys.argv[2:])
    chis = [int(x) for x in kw.pop('chis', '32,64,96,128').split(',')]
    init = [int(x) for x in kw.pop('init', '0,0').split(',')]
    cell = int(kw.pop('cell', len(init)))
    mixer_all = int(kw.pop('mixer', 0))
    p = {k: float(v) for k, v in kw.items()}
    if name == 'tfv':
        h = bond(p.get('dl', 3 / 16), p.get('hz', 1.783), J=p.get('J', 0.0), eps=p.get('eps', 0.0), Vzz=p.get('V', 1.0))
        bonds = [rot(h, 0), rot(h, 1)]; real = True
        for b in bonds: assert np.abs(b.imag).max() < 1e-13
    elif name == 'su4':
        bonds = [su4()]; real = True
    M = BM(bonds, cell, real)
    psi = MPS.from_product_state(M.lat.mps_sites(), init, bc='infinite', dtype=float if real else complex)
    t0 = time.time(); rows = []
    for ic, chi in enumerate(chis):
        pars = dict(trunc_params=dict(chi_max=chi, svd_min=1e-12), mixer=(ic == 0 or bool(mixer_all)), max_E_err=1e-11,
                    max_S_err=1e-7, max_sweeps=300, min_sweeps=20)
        info = dmrg.run(psi, M, pars)
        S = psi.entanglement_entropy()
        try: xi = float(psi.correlation_length())
        except Exception: xi = float('nan')
        dens = [float(np.mean(psi.expectation_value(f'E{a}{a}'))) for a in range(D)]
        r = dict(chi=chi, E=float(np.real(info['E'])), S=[float(x) for x in S], Smean=float(np.mean(S)), xi=xi, dens=dens,
                 t=round(time.time() - t0, 1))
        rows.append(r); print(json.dumps(r), flush=True)
    lx = np.log([r['xi'] for r in rows]); S = np.array([r['Smean'] for r in rows])
    sl = [6 * (S[i + 1] - S[i]) / (lx[i + 1] - lx[i]) for i in range(len(rows) - 1)]
    k = min(4, len(rows)); c = 6 * np.polyfit(lx[-k:], S[-k:], 1)[0] if len(rows) > 1 else float('nan')
    print(json.dumps(dict(final=1, model=name, p=p, init=init, slopes=sl, c_fit_last4=c, t=time.time() - t0)), flush=True)

if __name__ == '__main__':
    main()
