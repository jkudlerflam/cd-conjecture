"""Production DMRG for the m=4 word model with the K3 term: chi ladder per Z6 sector, entanglement profile per stage.

usage (from repo src/):
  python contrib/typhon_m4_labels_c_20261211/m4c_dmrg.py --L 64 --J 0.25 [--J2 J] [--c3 0.6667] \
      --sectors 0,2 --chis 128,256,512,1024 --bs 8 --budget-hours 46 --out ../results/X.json [--compo 2222]

Loops chi (outer) x sector (inner), so every sector reaches the same chi.  After every (chi, sector) stage the whole
result is rewritten to --out (Slurm time-outs lose only the stage in progress).  Before each new chi the predicted
stage time (last stage time x (chi_new/chi_old)^3, summed over sectors) is compared with the remaining budget.
--compo forces the initial composition (used for the c3 = 0 control, where composition is conserved).

Checkpoint/resume (promoted from resume_test/ on 2026-12-11; numerics identical to the pre-checkpoint driver,
kept as resume_test/m4c_dmrg_nockpt_ref.py): --ckpt PATH (default off).  With --ckpt, after every
finished (chi, sector) stage the MPS of every sector, all finished stage records, the per-sector stage times and the
NumPy RNG state are pickled atomically (PATH.tmp + os.replace).  If PATH exists at start, the run resumes from it:
finished stages are not recomputed, the next stage starts from the saved MPS, and --out is rewritten with every
finished stage.  The checkpoint must match the run's parameters (L, J, J2, c3, U, bs, chis, sectors, ...) or the
run aborts.  --budget-hours counts from the (re)start, so pass the remaining budget on resume."""
import argparse, json, os, sys, time, warnings, logging, pickle
warnings.filterwarnings('ignore')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from tenpy.algorithms.dmrg import TwoSiteDMRGEngine
import k3model, cfit

ap = argparse.ArgumentParser()
ap.add_argument('--L', type=int, required=True); ap.add_argument('--J', type=float, required=True)
ap.add_argument('--J2', type=float, default=None); ap.add_argument('--c3', type=float, default=k3model.C3_DEFAULT)
ap.add_argument('--sectors', default='0,2'); ap.add_argument('--chis', default='128,256,512,1024')
ap.add_argument('--bs', type=int, default=8); ap.add_argument('--U', type=float, default=5.0)
ap.add_argument('--max-sweeps', type=int, default=20); ap.add_argument('--min-sweeps', type=int, default=4)
ap.add_argument('--E-tol', type=float, default=1e-9); ap.add_argument('--budget-hours', type=float, default=1e9)
ap.add_argument('--compo', default=None); ap.add_argument('--seed', type=int, default=20261211)
ap.add_argument('--start', default='mix', choices=['mix', 'product'])
ap.add_argument('--kmix', type=int, default=8)
ap.add_argument('--mixer-off-after', type=int, default=10)
ap.add_argument('--out', required=True)
ap.add_argument('--ckpt', default=None, help='checkpoint file (outside results/); default off')
a = ap.parse_args()
np.random.seed(a.seed)
T0 = time.time(); budget = a.budget_hours * 3600
L, N = a.L, a.L // 8
chis = [int(x) for x in a.chis.split(',')]
J2 = a.J if a.J2 is None else a.J2
tb = time.time()
M = k3model.K3BlockModel(L, a.J, J2=J2, c3=a.c3, U=a.U, bs=a.bs)
info = dict(L=L, N=N, J=a.J, J2=J2, c3=a.c3, U=a.U, bs=a.bs, d=M.bsite.dim, nblocks=L // a.bs,
            mpo_chi=[int(c) for c in M.H_MPO.chi], nterms=M.nterms, nmoves=M.nmoves, build_sec=round(time.time() - tb, 1),
            chis=chis, seed=a.seed, start=a.start, kmix=a.kmix, mixer_off_after=a.mixer_off_after, max_sweeps=a.max_sweeps, E_tol=a.E_tol, threads=os.environ.get('OMP_NUM_THREADS'), compo_forced=a.compo)
print('model', json.dumps(info), flush=True)
sectors = {}
for z in [int(s) for s in a.sectors.split(',')]:
    if a.compo:
        compos = [tuple(int(c) for c in a.compo)]
    elif a.start == 'product':
        compos = [k3model.sector_composition(N, z)]
    else:
        compos = k3model.sector_compositions(N, z, a.kmix)
    for c in compos:
        _, xs = k3model.product_state(M, c)
        assert k3model.z6(xs) == z and len(xs) == N, (z, c)
    psi = k3model.superposition_state(M, compos) if len(compos) > 1 else k3model.product_state(M, compos[0])[0]
    sectors[z] = dict(psi=psi, compo0=compos, stages=[])
out = dict(info=info, sectors={})
last = {}
FP = dict(L=L, J=a.J, J2=J2, c3=a.c3, U=a.U, bs=a.bs, chis=chis, sectors=list(sectors), seed=a.seed, start=a.start,
          kmix=a.kmix, compo=a.compo, max_sweeps=a.max_sweeps, min_sweeps=a.min_sweeps, E_tol=a.E_tol,
          mixer_off_after=a.mixer_off_after)
if a.ckpt and os.path.exists(a.ckpt):
    with open(a.ckpt, 'rb') as f: ck = pickle.load(f)
    if ck['fp'] != FP:
        sys.exit(f'checkpoint {a.ckpt} does not match this run: {ck["fp"]} != {FP}')
    for z, s in sectors.items():
        s['psi'] = ck['psi'][z]; s['stages'] = ck['stages'][z]
    last = ck['last']; np.random.set_state(ck['rng'])
    print('resume', json.dumps(dict(ckpt=a.ckpt, done={str(z): [r['chi'] for r in s['stages']] for z, s in sectors.items()})), flush=True)


def save_ckpt():
    if not a.ckpt: return
    d = os.path.dirname(os.path.abspath(a.ckpt)); os.makedirs(d, exist_ok=True)
    ck = dict(fp=FP, psi={z: s['psi'] for z, s in sectors.items()}, stages={z: s['stages'] for z, s in sectors.items()},
              last=last, rng=np.random.get_state(), wall=time.time())
    tmp = a.ckpt + '.tmp'
    with open(tmp, 'wb') as f:
        pickle.dump(ck, f, protocol=pickle.HIGHEST_PROTOCOL); f.flush(); os.fsync(f.fileno())
    os.replace(tmp, a.ckpt)


def dump():
    for z, s in sectors.items():
        out['sectors'][str(z)] = dict(start=[''.join(map(str, c)) for c in s['compo0']], stages=s['stages'])
    gs = [(s['stages'][-1]['E'], z) for z, s in sectors.items() if s['stages']]
    out['ground_sector'] = min(gs)[1] if gs else None
    out['wall_sec'] = round(time.time() - T0, 1)
    tmp = a.out + '.tmp'; json.dump(out, open(tmp, 'w'), indent=1); os.replace(tmp, a.out)


for k, chi in enumerate(chis):
    if all(len(s['stages']) > k for s in sectors.values()): continue   # finished before a restart
    if k > 0:
        pred = sum(last[z] * (chi / chis[k - 1]) ** 3 for z in sectors)
        if time.time() - T0 + pred > budget:
            print(f'stop before chi={chi}: predicted {pred / 3600:.1f} h exceeds budget', flush=True)
            out['stopped_before_chi'] = chi; break
    for z, s in sectors.items():
        if len(s['stages']) > k: continue                                  # finished before a restart
        t0 = time.time()
        opts = dict(trunc_params=dict(chi_max=chi, svd_min=1e-12), max_E_err=a.E_tol, max_S_err=1e-5,
                    max_trunc_err=1.0, min_sweeps=a.min_sweeps, max_sweeps=a.max_sweeps, mixer=True,
                    mixer_params=dict(amplitude=1e-4, decay=1.5, disable_after=a.mixer_off_after), combine=True)
        eng = TwoSiteDMRGEngine(s['psi'], M, opts)
        E, psi = eng.run(); s['psi'] = psi
        st = eng.sweep_stats
        S = [float(v) for v in psi.entanglement_entropy()]
        R = np.array([psi.expectation_value(f'R{r}') for r in range(4)]).sum(axis=1)
        rec = dict(chi=chi, E=float(E), maxchi=int(max(psi.chi)), sweeps=int(eng.sweeps),
                   terr=float(st['max_trunc_err'][-1]) if st.get('max_trunc_err') else 0.0,
                   dE_last_sweep=float(st['E'][-1] - st['E'][-2]) if len(st.get('E', [])) > 1 else None,
                   sec=round(time.time() - t0, 1), S=S, Smid=cfit.s_mid(S), Rtot=[float(x) for x in R],
                   cc_all=cfit.cc_fit(S, L, 'all'), cc_central=cfit.cc_fit(S, L, 'central'))
        if s['stages']:
            p = s['stages'][-1]
            rec['dS_max'] = max(abs(x - y) for x, y in zip(S, p['S'])); rec['dE'] = rec['E'] - p['E']
        s['stages'].append(rec); last[z] = rec['sec']
        save_ckpt()
        print(f"L={L} J={a.J} c3={a.c3:.4f} z={z} chi={chi} E={E:.10f} maxchi={rec['maxchi']} sw={rec['sweeps']} "
              f"terr={rec['terr']:.2e} Smid={rec['Smid']:.4f} c_all={rec['cc_all']['c']:.3f} "
              f"c_cen={rec['cc_central']['c']:.3f} dS={rec.get('dS_max', float('nan')):.2e} "
              f"dE={rec.get('dE', float('nan')):.2e} R={np.round(R, 3).tolist()} {rec['sec']}s", flush=True)
        dump()
dump()
print('done', round(time.time() - T0, 1), 's', flush=True)
