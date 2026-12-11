"""Tasks 2-3 on the only P4-changing admissible branch: generic q' (q' != e^2, 3e^2), where P4 = {all gaps >= 5}.
For each jet set: order-5 operator on P4 after one-body (u5,t5,f5,scalar) counterterms; K6 on P4 with and without
the order-6 one-body counterterm (fit on the N<=1 sector); classification of every nonzero K6 element.
Usage: python task23_generic.py q L ntrials"""
import sys, json, time
from core import *
from classify import table
q = int(sys.argv[1]); L = int(sys.argv[2]); ntr = int(sys.argv[3]); amp = 0.3
rng = np.random.default_rng(200 + q)
cn = lambda: rng.normal() + 1j*rng.normal()


def classify_all(P4, K, L, tol=1e-8):
    nn = np.array([popcount(s) for s in P4])
    out = {'N1_hops': {}, 'N_changing_max': 0., 'offdiag_Nconserving_classes': {}, 'two_body_diag': {}}
    pos = {int(s): i for i, s in enumerate(P4)}
    i1 = pos[1]
    for j in range(L):
        if (1 << j) in pos and abs(K[pos[1 << j], i1]) > tol and j != 0:
            out['N1_hops'][str(j if j <= L//2 else j-L)] = [K[pos[1 << j], i1].real, K[pos[1 << j], i1].imag]
    for a in range(nn.max()+1):
        for b in range(nn.max()+1):
            if a != b:
                out['N_changing_max'] = max(out['N_changing_max'], float(np.abs(K[np.ix_(nn == a, nn == b)]).max(initial=0)))
    T = table(P4, K, L)
    for key, v in T.items():
        if key[1] == 0 and key[2] == 0:
            out['two_body_diag'][str(key[0])] = float(np.mean(v).real)
        else:
            out['offdiag_Nconserving_classes'][str(key)] = [float(np.mean(v).real), float(np.mean(v).imag)]
    # many-body off-diagonal elements in N-conserving blocks that are not one-body hops
    off = K - np.diag(np.diag(K))
    cnt = 0
    for r, c in zip(*np.nonzero(np.abs(off) > tol)):
        if nn[r] == nn[c] and nn[r] >= 2:
            cnt += 1
    out['N>=2_offdiag_count'] = cnt
    return out


rows = []
for tr in range(ntr):
    t0 = time.time()
    if tr == 0:
        ex = {2: {'p': 1.0}}            # q' = q+1
    else:
        ex = {1: {'v': amp*rng.normal(), 'a': amp*cn(), 'b': 0}, 2: {'v': amp*rng.normal(), 'a': amp*cn(), 'b': amp*cn(), 'p': 1.0 + amp*cn()}}
        ex[1]['b'] = ex[1]['a']        # common shift z (keeps |a-b| = 2)
        for k in (3, 4, 5, 6):
            ex[k] = {**{kk: amp*cn() for kk in 'pab'}, 'v': amp*rng.normal()}
    J, o, rep = full(L, q, ex, ct6=False)
    if o is None:
        print(tr, 'not admissible', rep); continue
    P4 = o['P4']
    mg = sorted(set(min(gaps_of(int(s), L)) for s in P4 if popcount(s) >= 2))
    row = dict(trial=tr, L=L, q=q, P4_dim=len(P4), min_gaps_P4=mg[:3], res5=rep['res5'], order5_on_P4=rep['order5_on_P4'],
               order4_on_P4=rep['order4_on_P4'], min_gap4=rep['min_gap4'])
    row['K6_raw'] = classify_all(P4, o['F'][2], L)
    nn = np.array([popcount(s) for s in P4]); sel = nn <= 1
    c, row['res6_N01'] = fit_onebody(L, o['F'][2], P4, P4, sel, sel)
    J2 = add_jets(J, {6: counter(c)}); row['ct6'] = [complex(x).real for x in c]
    o2 = staged(L, J2, 6)
    row['K6_after_ct6'] = classify_all(P4, o2['F'][2], L)
    row['seconds'] = time.time() - t0
    rows.append(row)
    print(tr, 'P4', len(P4), 'mingaps', mg[:3], 'res5', f"{rep['res5']:.1e}", 'raw hops', {k: np.round(v, 4).tolist() for k, v in row['K6_raw']['N1_hops'].items()},
          '| after ct6: hops', row['K6_after_ct6']['N1_hops'], 'Nchg', f"{row['K6_after_ct6']['N_changing_max']:.1e}",
          'N>=2 offdiag', row['K6_after_ct6']['N>=2_offdiag_count'], 'classes', row['K6_after_ct6']['offdiag_Nconserving_classes'],
          'diag', {k: round(v, 4) for k, v in row['K6_after_ct6']['two_body_diag'].items()}, f'{row["seconds"]:.1f}s', flush=True)
json.dump(rows, open(os.path.join(HERE, f'task23_generic_q{q}_L{L}.json'), 'w'), indent=1)
