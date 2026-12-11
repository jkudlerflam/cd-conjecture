"""Shared setup for ladder_fd: imports lad.py read-only from ladders_r2/effective (sys.path)."""
import sys, os, time, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.environ.get('LFD_OUT', os.path.join(HERE, 'data'))  # scratch output dir (copied to data/ before sync)
LAD = os.path.abspath(os.path.join(HERE, '../../../d4_nn_unbounded_20261211/ladders_r2/effective'))
sys.path.insert(0, LAD)
from lad import Model, params, cyc_reps  # noqa

def point(name):
    """Named parameter points; couplings in units of t_m (converted here)."""
    if name.startswith('m3'):
        V = float(name.split('_V')[1]) if '_V' in name else -2.2
        m = 3; P = dict(tau=1, W=10, Vp=V, Vm=V, X=-2)
    elif name == 'm4':
        m = 4; P = dict(tau=0.1, W=1000, lam_like=10, lam_un=-1)
    elif name == 'm3_free':      # calibration: decoupled legs, no contacts
        m = 3; P = dict(tau=0.0)
    elif name == 'm4_free':
        m = 4; P = dict(tau=0.0)
    else:
        raise ValueError(name)
    return m, P

def model(name, L):
    m, P = point(name)
    t = params(m)['t']
    kw = {k: v * t for k, v in P.items()}
    return Model(m, L, **kw), t
