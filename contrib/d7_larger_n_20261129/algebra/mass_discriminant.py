"""At a chosen safe rational mass, verify generic physical nonresonance modulo a prime."""
import argparse
from fractions import Fraction
import json
from math import lcm
from pathlib import Path
import sys

import numpy as np

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE.parent/'d7_campaign_20261129'))
import pair_discriminant as pairs


def mod(value, prime):
    ratio = Fraction(value)
    return ratio.numerator*pow(ratio.denominator, -1, prime) % prime


def hopping(n, mass, prime):
    size = n+1
    # The transverse row recurrence used in the root certificates is independent.
    path = mod(mass, prime)*np.eye(size, dtype=np.int64)
    path -= np.eye(size, k=1, dtype=np.int64) + np.eye(size, k=-1, dtype=np.int64)
    identity = np.eye(size, dtype=np.int64)
    grid = (np.kron(path, identity) + np.kron(identity, path)) % prime
    resolvent = pairs.inverse_mod(grid, prime)
    assert np.array_equal(grid @ resolvent % prime, np.eye(size**2, dtype=np.int64))
    x = resolvent[:,n*size]
    pos = np.arange(size**2)[:,None]
    u = x[:,None]*(pos//size == np.arange(n))
    v = x[:,None]*(pos%size == np.arange(n))
    return -2*((u.T @ resolvent)%prime)@v % prime


def certificate(n, mass, source=None):
    if source is None:
        controls = tuple(map(str,pairs.WITNESSES['two_swaps_and_no_fields']))
    else:
        data = json.loads(source.read_text())
        assert data['n'] == n and Fraction(data['mass']) == Fraction(mass)
        controls = (data['mu'],data['eta'],*data['kappaL'],*data['kappaR'])
    order = lcm(n+2,4)
    for i, prime in enumerate(pairs.primes_in_progression(order,65000)):
        if i == 20:
            raise ValueError('No squarefree specialization among the tested primes')
        if any(Fraction(x).denominator % prime == 0 for x in (mass,*controls)):
            continue
        assert 4*(n+1)**2*prime**2 < np.iinfo(np.int64).max
        root = pairs.primitive_root_of_unity(order,prime)
        try:
            t = hopping(n,mass,prime)
            bg = pairs.physical_background(n,prime,root,tuple(mod(v,prime) for v in controls))
            poly = pairs.determinant_polynomial(t,bg,prime)
        except ZeroDivisionError:
            continue
        products = pairs.pair_polynomial(poly,prime)
        gcd_degree = pairs.repeated_factor_degree(products.copy(),prime)
        if gcd_degree == 0:
            return dict(n=n,mass=str(mass),controls=controls,prime=prime,generator=root,
                        detT=pairs.determinant_mod(t,prime),product_count=len(products)-1,
                        gcd_degree=gcd_degree)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--n', type=int, required=True)
    parser.add_argument('--mass', required=True)
    parser.add_argument('--source', type=Path)
    parser.add_argument('-o',type=Path)
    args = parser.parse_args()
    result = json.dumps(certificate(args.n,args.mass,args.source),indent=2)+'\n'
    if args.o:
        args.o.write_text(result)
    else:
        print(result,end='')
