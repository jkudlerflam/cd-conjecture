# The finite-ring quartet response at other phases

`medium_phi.py` is `contrib/qubit_detuned_quartet_20261118/medium.py` with the phase and chemical potential read
from the environment (PHI, MU) and the output path from OUT. Run from the repository root:

    QDIR=contrib/qubit_stable_two_modes_20261118 PHI=1.5707963267948966 OUT=fl_pi2.json python -B contrib/quartet_lock_bound_20261125/quartet_phi/medium_phi.py --mode four-leg

It reproduces the saved φ = 1.53 values exactly (`fl_153.json` against `four_leg.json` there). The four-leg
coefficient g4,L/t at zero cutoff, at the fixed chemical potential −2.1426 t:

| φ | L = 20 (N) | L = 24 (N) |
|---|---|---|
| π/2 | −0.000851 (4) | −0.00260 (6) |
| 1.55 | −0.000519 (4) | −0.000543 (6), gap 0.004 t |
| 1.53 | −0.000309 (3) | −0.00123 (5) |
| 1.51 | −0.000470 (3) | −0.00144 (5) |

The ground-state particle number changes with φ at fixed μ, and at fixed N the value still moves by a factor of
1.2 to 1.5 over Δφ = 0.02, following level gaps of 0.004 to 0.06 t. This is a finite-ring response, not a
continuum coupling (as the original contribution says), and it cannot measure the ratio of the quartet couplings
at the two bonds.
