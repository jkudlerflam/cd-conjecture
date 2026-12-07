"""Coordinated decimal rounding on the physical fields and real swaps.

The small linear programs propose exact decimals. Only the subsequent
interval polynomial checks certify a proposal. No assumption on the
other ordered bands is needed in those checks.
"""
import argparse
from decimal import Decimal
from itertools import permutations
import json
from math import ceil, floor
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parents[1]
OLD = HERE.parent/'d7_seven_bit_retuning_20261203'
sys.path.insert(0,str(HERE.parent/'d7_simple_coefficients_20261129'/'search'))
from sparse_band import carrier, onsite

UNIT = 1e-8
ENERGY = 1e-10
REAL = [0,1,2,4]


def physical(seed):
    return [Decimal(seed['mu'])+Decimal(seed['eta']),Decimal(seed['mu']),
            Decimal(seed['kappaL'][0]),Decimal(seed['kappaR'][0])]


def proposed(seed, values):
    ul,ur,lr,rr = values
    return dict(n=7,mass=seed['mass'],mu=str(ur),eta=str(ul-ur),
                kappaL=[str(lr),seed['kappaL'][1]],kappaR=[str(rr),seed['kappaR'][1]])


def linear_screen(seed):
    n = seed['n']
    ul,ur,lr,rr = map(float,physical(seed))
    m = onsite(n,[ul,ur,lr,float(seed['kappaL'][1]),rr,float(seed['kappaR'][1])])
    t = carrier(n,float(seed['mass']))
    k = 2*np.pi*np.arange(768)/768
    z = np.exp(1j*k)[:,None,None]
    vals, vecs = np.linalg.eigh(m+z*t+z.conj()*t.T)
    e = vals[:,4]
    rising = e > np.roll(e,1)
    indices = np.flatnonzero(rising != np.roll(rising,-1))
    sign = np.sign(e[indices])
    if len(indices)!=10 or np.any(sign == np.roll(sign,1)):
        raise ValueError('Seed does not have the expected alternating extrema of band five')
    basis = np.array([onsite(n,x) for x in np.eye(6)[REAL]])
    v = vecs[indices,:,4]
    slopes = np.einsum('ki,dij,kj->kd',v.conj(),basis,v).real
    return -sign[:,None]*slopes*(UNIT/ENERGY),sign*e[indices]/ENERGY


def decimal_grid(lo,hi,center):
    for digits in range(4,14):
        power = 10**digits
        a,b = ceil(lo*power),floor(hi*power)
        if a<=b:
            values = sorted(range(a,b+1),key=lambda x:abs(x-center*power))[:6]
            return [Decimal(v).scaleb(-digits) for v in values]
    return []


def screen(seed, min_energy):
    a,b = linear_screen(seed)
    b -= min_energy
    c = np.array(list(map(float,physical(seed))))
    records = set()
    for order in permutations(range(4)):
        def branch(depth, bounds, values):
            if depth==4:
                records.add(tuple(values))
                return
            i = order[depth]
            ends = []
            for sign in (1,-1):
                r = linprog(sign*np.eye(4)[i],a,b,bounds=bounds,method='highs')
                if not r.success:
                    return
                ends.append(c[i]+r.x[i]*UNIT)
            for number in decimal_grid(*ends,c[i]):
                x = (float(number)-c[i])/UNIT
                new = bounds.copy()
                new[i] = (x,x)
                vals=values.copy()
                vals[i]=number
                branch(depth+1,new,vals)
        branch(0,[(-200.,200.)]*4,[None]*4)
    # Number of decimal places in the four literal weak real controls.
    def rank(row):
        digits=[-v.normalize().as_tuple().exponent for v in row]
        disp=(np.array(list(map(float,row)))-c)/UNIT
        return (sum(digits),max(digits),-float(np.min(b-a@disp)))
    return [dict(physical=[str(v) for v in row],input=proposed(seed,row),
                 digit_sum=rank(row)[0],max_places=rank(row)[1],
                 predicted_minimum_signed_extremum_tau=(-rank(row)[2]+min_energy)*ENERGY)
            for row in sorted(records,key=rank)]


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--seed',type=Path,default=OLD/'witnesses'/'five_modes.json')
    p.add_argument('--min-energy',type=float,default=.02,
                   help='minimum signed extremum in units of 1e-10 tau')
    p.add_argument('--number',type=int,default=8)
    p.add_argument('--output',type=Path)
    args=p.parse_args()
    rows=screen(json.loads(args.seed.read_text()),args.min_energy)
    data=dict(input=str(args.seed.name),proposals=len(rows),best=rows[:args.number])
    encoded=json.dumps(data,indent=2)+'\n'
    if args.output:
        args.output.write_text(encoded)
    print(encoded,end='')
