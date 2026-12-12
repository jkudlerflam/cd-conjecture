"""Energy formula (20) with the continued root branch of (18) versus sparse ED of bond (2),
on a grid of (P, gamma) covering the corners of the strict chamber.
Even N=2..14 on both sides of pi/2; odd N=3..13 for gamma >= pi/2 (the proof's scope).
Also reports odd N with gamma < pi/2 (outside the proof's scope) for information."""
import numpy as np, edlib as e, sys
from thetalib import *
Ps = [0.15, 0.3, 0.6, 1.0, 2.0, 4.0]
gs = [0.08, 0.4, 0.9, 1.4, np.pi/2, 1.75, 2.3, 2.8, 3.06]
NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 14
worst_in, worst_out, fails = 0, 0, []
count = 0
for P in Ps:
    for g in gs:
        A, B, C, c0, Mu = couplings(P, g)
        x_prev = {}
        for N in range(2, NMAX+1):
            inscope = (N % 2 == 0) or g >= np.pi/2-1e-12
            try:
                x = solve_roots(N, P, g, steps=60)
            except Exception as ex:
                fails.append((N, P, g, 'cont')); continue
            Fb = F_bethe(N, P, g, x)
            Fed = e.ring_energy(e.xyz_bond((-A, -B, C)), N)
            err = abs(Fb-Fed)/Mu
            if inscope:
                worst_in = max(worst_in, err); count += 1
                if err > 1e-8: fails.append((N, P, g, err))
            else:
                worst_out = max(worst_out, err)
        print(f"P={P} g={g:.3f} A/M={A/Mu:.4f} B/M={B/Mu:.4f} C/M={C/Mu:+.4f} done, worst so far {worst_in:.2e}", flush=True)
print("in-scope comparisons:", count, " max |F_(20)-F_ED|/M =", worst_in)
print("odd N, gamma<pi/2 (not claimed): max error/M =", worst_out)
print("failures:", fails)
