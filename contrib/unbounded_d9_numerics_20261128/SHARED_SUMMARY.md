# Proposed shared summary

Team D completed an independently audited literal modified-d=9 checkpoint.
At fixed n=2 coefficients, a three-cell physical L=9 calculation retains
84672 invariant even-sector states and all64 Fock code states. After
QR/Rayleigh–Ritz polishing, the complete low-band matrix differs from the
full finite-g second-order operator by1.9078e-11 at lambda=.1 and1.1896e-12
at.05 (power4.00335). IAS job17797422 completed0:0 in82s. Residuals are
below1e-14; the smallest internal spacings remain below the declared
100-times-residual diagnostic floor, so no c was fitted.

A new independently checked finite bound proves the entire216000-state
selected three-cell tiling has exactly64 low states, all even parity:
total port norm sqrt(2), charged-gap lower bound7329/43670, and min–max
separation >.0264/.0971. This is not global tiling selection. Additional
L6 tests compare all parities of three specific live tilings, at identical
head coefficient and phases, and favor the intended n2/M2 tiling.

Full-Fock60/80-digit coefficients and independent Wick audits show why
empty-vacuum quadratic root counts alone are insufficient: Team C's
apparent2-root extraction returns to4 roots when retained interactions
are reorganized in the leading free sea. The operator and microscopic
field are unchanged; interacting self-consistency/RG remains open. The
new diagnostic still has coefficient spread~1e11–4e11 and no simplicity
or robustness theorem.

Two shortcuts failed precisely: the old moderate coefficient point has
no leading crossings, and M2 has a large winding correction. An mpmath
negative-index source bug was narrowly repaired with coordinator
approval; corrected code reproduces every saved70-digit root exactly,
without altering historical output or the all-n analytic proof.

[RESULTS.md](RESULTS.md), [CLAIMS.md](CLAIMS.md), [RUNS.md](RUNS.md) and
[INTERFACE.md](INTERFACE.md) supply exact scopes, parameters and provenance.
No microscopic compact unitary CFT central charge or unbounded-c theorem
is established. Team C is separately deriving the complete connected M3
K4 using the frozen outputs; that work is not claimed complete by Team D.
