"""vumps_tuned.py, keeping a copy of the state after every chi (state.npz -> state_chi<N>.npz)."""
import os, sys, shutil, numpy as np
_rep = os.replace
def rep(a, b):
    _rep(a, b)
    if str(b).endswith('.npz') and os.path.exists(b):
        try:
            z = np.load(b); chi = z['AL0'].shape[0]
            shutil.copy(b, str(b)[:-4] + '_chi%d.npz' % chi)
        except Exception as e:
            print('keep failed', e)
os.replace = rep
sys.argv = sys.argv[:1] + sys.argv[1:]
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'vumps_tuned.py')).read())
