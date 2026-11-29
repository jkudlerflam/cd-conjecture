"""Original unbiased seven-state bond with one additional WR1 projector."""
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from bond import Bond, INDEX, matrix
from selector_checks import flat_selector


def literal_matrix(data, g, lam):
    n = int(data['n'])
    if n != 5:
        raise ValueError('This coefficient witness uses five bits per cell')
    psi = math.pi/(n+2)
    weight0 = (2/(n+2))*math.sin(psi)**2
    tau = lam**2*g**2*weight0**2
    nu, sigma, gamma = flat_selector(n+1)
    delta = float(data['mass'])-2*math.cos(psi)
    mu, eta, zeta = (float(data[k]) for k in ('mu','eta','zeta'))
    left, right = (complex(*map(float, data[k])) for k in ('kappaL','kappaR'))
    base = Bond(head_energy=nu, active_gap=delta, port_ab=-lam, port_ba=lam,
                conversion_right=g, field_l1=tau*(mu+eta), field_r1=tau*mu,
                swap_ll=tau*left,swap_rr=tau*right)
    h=matrix(base)
    index=7*INDEX['W']+INDEX['R1']
    h[index,index]+=tau*zeta
    epsilon=tau*(max(abs(mu+eta),abs(mu))+max(abs(left),abs(right))+abs(zeta))
    cut=math.sqrt(2)*abs(lam)
    return h,dict(tau=tau, weight0=weight0, delta=delta, nu=nu, g=g, lam=lam,
                  sigma=sigma, gamma=gamma, epsilon=epsilon,
                  active_gap_after_conversion_lower=delta-abs(g),
                  selector_margin_lower=sigma*(1-epsilon/gamma)-2*cut)
