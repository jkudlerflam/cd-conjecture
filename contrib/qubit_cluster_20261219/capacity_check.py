"""Check angular measure with the three elementary lattice shifts."""
from math import log, pi, sqrt

import numpy as np

from threshold import h


def annulus(inner, outer):
    # Use a sharp log ramp, whose two boundary shells are subleading.
    width = log(outer/inner)
    bound = int(sqrt(1.5)*outer)+4
    a = np.arange(2, bound+1, dtype=float)

    def ramp(u, v):
        r2 = (2/3)*(u*u+u*v+v*v)
        return np.clip(.5*np.log(r2/(inner**2)), 0, width)

    energy = 0.
    for start in range(2, bound+1, 64):
        c = np.arange(start, min(bound+1, start+64), dtype=float)[:, None]
        initial = ramp(a, c)
        for da, dc in ((-1, 0), (1, -1), (0, 1)):
            diff = ramp(a+da, c+dc) - initial
            energy += np.sum(diff**2 * ((a+da>=2) & (c+dc>=2)))
    return energy/width


if __name__ == "__main__":
    r = (h+2-sqrt(h*(4+h)))/2
    b = ((1-r*r)/2)**2 + ((1-r)*(1+r*r)/2)**2/(1-r*r)
    C3 = h*pi/sqrt(3)
    print(f"h={h:.11f} b={b:.11f} C3={C3:.11f}")
    print(f"slope={-b*b/C3:.11f} density={b/C3:.11f} critical={1/sqrt(6*C3):.11f}")
    print("inner outer angular")
    for inner in (4, 8, 16, 32, 64):
        val = annulus(inner, inner*32)
        print(f"{inner:5d} {32*inner:5d} {val:.9f}")
    print(f"limit       {pi/sqrt(3):.9f}")
    assert abs(val - pi/sqrt(3)) < 0.02
