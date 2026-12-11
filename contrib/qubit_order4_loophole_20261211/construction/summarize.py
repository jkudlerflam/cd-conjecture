"""Collect the numbers quoted in CONSTRUCTION.md from the JSON outputs into summary.json."""
import json, glob, os
HERE = os.path.dirname(os.path.abspath(__file__))
out = {'task1': [], 'generic_branch': []}
for f in sorted(glob.glob(os.path.join(HERE, 'task1_penalty_q*_L*.json'))):
    rows = json.load(open(f))
    out['task1'].append(dict(file=os.path.basename(f), trials=len(rows),
        max_abs_c3_minus_pred=max(abs(r['c3']-r['pred_c3']) for r in rows),
        max_abs_c4_minus_pred=max(abs(r['c4']-r['pred_c4']) for r in rows),
        max_fit_residual=max(r['fit_residual'] for r in rows), max_offdiag=max(r['offdiag'] for r in rows),
        max_res2=max(r['res2'] for r in rows), max_res3=max(r['res3'] for r in rows),
        P2_dim=rows[0]['P2_dim'], max_seconds=max(r['seconds'] for r in rows)))
for f in sorted(glob.glob(os.path.join(HERE, 'task23_generic_q*_L*.json'))):
    rows = json.load(open(f))
    out['generic_branch'].append(dict(file=os.path.basename(f), trials=len(rows),
        P4_dim=rows[0]['P4_dim'], min_gaps=rows[0]['min_gaps_P4'], max_res5=max(r['res5'] for r in rows),
        raw_N1_hop_ranges=sorted({k for r in rows for k in r['K6_raw']['N1_hops']}),
        after_ct6_N1_hops=sorted({k for r in rows for k in r['K6_after_ct6']['N1_hops']}),
        after_ct6_offdiag_classes=sorted({k for r in rows for k in r['K6_after_ct6']['offdiag_Nconserving_classes']}),
        after_ct6_N_changing_max=max(r['K6_after_ct6']['N_changing_max'] for r in rows),
        after_ct6_Nge2_offdiag_count=max(r['K6_after_ct6']['N>=2_offdiag_count'] for r in rows),
        two_body_diag_trial0=rows[0]['K6_after_ct6']['two_body_diag'], max_seconds=max(r['seconds'] for r in rows)))
json.dump(out, open(os.path.join(HERE, 'summary.json'), 'w'), indent=1)
for k, v in out.items():
    for r in v:
        print(k, r)
