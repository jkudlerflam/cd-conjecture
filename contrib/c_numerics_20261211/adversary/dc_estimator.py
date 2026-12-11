"""Apply effective_d8's Delta-c estimator (copied logic from effective_d8/summarize.py) to a DMRG json."""
import sys, json, numpy as np
sys.path.insert(0, '../effective_d8')
from estimator_test import est
for f in sys.argv[1:]:
    r = json.load(open(f)); N = r['Ncell']; F = len(r['kfs'])
    dS = np.array(r['S_cells']) - np.array(r['S_free_cells']); x = np.arange(1, N); dcs = []
    for lo, hi in ((0.2, 0.8), (0.25, 0.75), (0.3, 0.7), (0.15, 0.85)):
        sel = (x >= lo*N) & (x <= hi*N)
        X = np.log(2*N/np.pi*np.sin(np.pi*x[sel]/N)); A = np.vstack([X, np.ones(sel.sum())]).T
        dcs.append(6*np.linalg.lstsq(A, dS[sel], rcond=None)[0][0])
    dcs += [est(r['S_cells'], N, w) - est(r['S_free_cells'], N, w) for w in (2, 4)]
    print(f, 'V', r['param'], 'N', N, 'chi', r['max_bond'], 'trunc %.1e' % r['trunc_err'],
          'c = F+dc = %.2f +- %.2f' % (F+np.mean(dcs), np.ptp(dcs)/2), 'raw c_fit %.2f (free %.2f)' % (r['c_fit'], r['c_fit_free']))
