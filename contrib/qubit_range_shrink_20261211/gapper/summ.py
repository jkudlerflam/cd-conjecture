import json, sys
for line in open(sys.argv[1]):
    o = json.loads(line)
    hdr = {k: o.get(k) for k in ('design', 'rp', 'L', 'seed', 'scale', 'n_legal', 'zeroP_iff_legal', 'leakage_moves',
                                 'mixed_components', 'legal_spec_err', 'refname', 'n_ill_components', 'max_comp', 'time_s')}
    print(hdr)
    for r in o['runs']:
        print('   kappa=%-5g margin/Delta=%8.3f  proofbound/Delta=%8.3f proof_ok=%s nexact=%d' % (
            r['kappa'], r['margin_over_Delta'], r['proof_lower_bound_margin'] / o['Delta'], r['proof_ok'], r['n_exact']))
