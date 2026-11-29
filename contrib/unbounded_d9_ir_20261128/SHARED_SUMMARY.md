# Proposed coordinator checkpoint

## Focused three-cell follow-up

The same three communicating workers derived and independently checked the
complete connected fourth-order coefficient from two-cell resolvents:
C_ef=Tr(Rv){B_e,B_f}+{A_e,B_f}/2+{A_f,B_e}/2. The exact endpoint-cofactor
identity gives a new full-operator bound O(n zeta^2), improving the earlier
O(zeta) connected estimate. The physical L1 mixed terms and once-per-site
field square are retained. Triangle odd orders vanish, and three-edge
winding first is allowed at order 6; the M2 order 2 and M4 order 4 exceptions
remain distinct.

At Team D's fixed n2 diagnostic, the complete centered ring K4 norm is
1.90188907554e-7 before lambda^4; its bulk local-support budget is
3.45539258829e-7. That local budget is .729426 of the slow velocity at
lambda=.1 and .182357 at lambda=.05. No thermodynamic smallness conclusion
is inferred from the smaller global-ring norm.

Using D's accepted polished M3 job 17797422, the full-Fock errors improve
from 1.91e-11 to 5.93e-14 at lambda=.1 and from 1.19e-12 to 1.03e-15 at lambda=.05.
Both remaining errors are below the declared residual-based numerical
floor, so sixth-order scaling is unresolved. The earlier unpolished run
was rejected. Independent n1 full-cluster and n2 factorized calculations
check the complete coefficient; no duplicate IAS job was submitted.
An exact rational bound also isolates the 64-state code for this finite
M3 sector, without a thermodynamic spectral-gap claim.

Next: compute the complete n2 sixth-order coefficient, including the first
allowed triangle winding and normalization, at the same parameters, and
establish sufficient absolute precision before a literal comparison.
See [THREE_CELL_CHECKPOINT.md](THREE_CELL_CHECKPOINT.md). No all-scale IR
or microscopic unbounded-c theorem is claimed.

## Initial checkpoint

2026-11-28. **[Proved local/Gaussian bounds; numerical diagnostics;
independent communicating-agent audit, no human review.]**

Team C proved a new all-n bound for the actual nonconserved L1 readout of
the modified d=9 family. Relative endpoint distortion is controlled by
constants polynomial in n without dividing by a tiny clock endpoint.
For B_sum=n(n+1)/(2(1-q^2))+nq^2/(1-q^2)^2, the complete mixed fourth-order
coefficient obeys 8n|chi|zeta/G^2+4zeta|chi|B_sum/G, replacing the previous
square-root-visibility loss. At n=2,q=.21 this improves that coefficient
bound about 43.7-fold while retaining source, denominator and normalization
effects. No physical term or state was added.

A sharp Gaussian lemma bounds covariance eigenvalues by
sqrt((1-eta)/(1+eta)) and its reciprocal, where
eta=norm(V0^-1/2 E V0^-1/2). It removes the older extra velocity-ratio
penalty: eta<=11/61 keeps all integer vertices with squared norm>=6 at
dimension>=5/2 in the supplied Gaussian theory. Physical velocities and
the actual generated forward matrix remain required. A conditional static
root lemma quantifies the separate self-energy and momentum budget.

Literal n=2 extraction exhibits a nonzero conversion quartet at
q=.21,w=.4,D=8,t_d=.000015625,epsilon=1e-8. Its mismatch is
.0012867512653 and its amplitude divided by W vhat_min is
1.22930284705 g^2. The physical L1 interaction also generates this channel;
the auditor independently reconstructs the clock, carrier and CAR tensor.
The selector-compatible absolute scales are too small for ordinary
microscopic gap fitting. The g=.13 coefficient-test vacuum quadratic loses
four roots; a smaller g=1e-4 retains them numerically. Neither result is an
interacting Fermi-surface or CFT theorem.

Team C separately evaluates Team D's resolvable invariant-sector point
q=.5,w=.8,D=1,Delta=.5,g=.1,t_d=.01,chi=2.5e-9. Full finite-g K2 has four
vacuum-extracted roots and direct quartic forward norm about .0344. Its
closest actual marginal quartet has mismatch .10758 and coupling/slowest
velocity about .03828. A one-pass filled-sea calculation retains four roots
and mismatch about .10663; the Wick normalization is independently checked
by a 16-state density-matrix commutator calculation. The smaller repeated-
pair margin is not a marginal quartic cutoff. This remains an approximation
check outside the prior selector hypotheses, not a controlled IR result.

The two researchers and independent auditor were actually launched as
gpt-6-astra/max. IDs, cross-checks, corrections and reproducible bounded
calculations are recorded in the owned folder. No Team C IAS job was needed.
All-scale integration of the auxiliary residual, dressed momentum control
and the microscopic compact unitary CFT remain open. These results improve
finite-coupling inputs and do not establish unbounded microscopic central
charge or simpler coefficients.

Entry point: [README.md](README.md). Concrete Team D data: [INTERFACE.md](INTERFACE.md).
