"""Pair momentum and boson peaks with the frozen C193 estimators (ana193.py functions), plus per-range values."""
import sys,json,numpy as np
sys.argv=[sys.argv[0]]+sys.argv[1:]
import ana193 as A
fz=json.load(open('frozen.json'))
for fn in sys.argv[1:]:
    d=A.from_qubit(fn); o=A.frozen_estimates(d,fz)
    print(fn.split('/')[-1],'n=%.4f'%o['nmid'],'boson k/pi=',[round(p['k']/np.pi,4) for p in o['b']],'eta_b per range',[np.round(p['eta'],3).tolist() for p in o['b']],
          '| pair3 Q/pi=%.4f eta=%s | pair2 Q/pi=%.4f eta=%s | Kc_list=%s'%(o['pair3']['Q']/np.pi,np.round(o['pair3']['eta'],3).tolist(),o['pair2']['Q']/np.pi,np.round(o['pair2']['eta'],3).tolist(),np.round(o['Kc_list'],3).tolist()))
