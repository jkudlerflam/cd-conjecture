"""Explain the two reported forward eta values using the same physical U."""
import hashlib
import json
import numpy as np
from matching import HERE,CONTRIB
from vertices import chiral_projection


def main():
    source=HERE/'threecell_inputs/polished_job17797422/resolvable_80.json'
    leading_source=HERE/'threecell_inputs/polished_job17797422/leading_symbols.json'
    data=json.loads(source.read_text())
    leading=json.loads(leading_source.read_text())['resolvable']
    U=np.array(data['quartic']['real'],float)+1j*np.array(data['quartic']['imaginary'],float)
    rows=[]
    for label,reference in [('leading_g_squared',leading),('finite_g_vacuum_extracted',data['quadratic_symbol'])]:
        fermi={'roots':[dict(row,slope=row['slope_per_lambda_squared']) for row in reference['roots']]}
        projection=chiral_projection(U,fermi,2)
        rows.append({'reference':label,'roots':fermi['roots'],
                     'relative_forward_quartic_norm':projection['relative_forward_operator_norm']})
    out={'status':'Same exact-in-g quartic tensor, different explicitly specified physical vectors/slopes; neither is a full matching budget.',
         'rows':rows,
         'conclusion':'The .03666753 versus .03440321 difference comes from leading versus finite-g vacuum-quadratic reference bands, not a factor-of-two or chirality convention.',
         'source_sha256':{str(path.relative_to(CONTRIB.parent)):hashlib.sha256(path.read_bytes()).hexdigest()
                          for path in (source,leading_source)}}
    (HERE/'reference_projection_check.json').write_text(json.dumps(out,indent=2)+'\n')
    print([(row['reference'],row['relative_forward_quartic_norm']) for row in rows])


if __name__=='__main__':
    main()
