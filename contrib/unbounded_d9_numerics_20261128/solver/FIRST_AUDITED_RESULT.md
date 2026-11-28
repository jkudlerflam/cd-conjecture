# First audited numerical checkpoint

The manager's IAS run `uc28-d-finite-audit-v2-20261128t2351`, job 17797333,
completed the independent literal finite-sector suite. The solver worker
read the fetched `comparison.json`, `ring_author.json` and `ring_audit.json`.
The independent auditor separately reconstructed the bond and sector,
not merely the same scalar carrier formula.

At the new q=.5, w=.8, D=1, Delta=.5, g=.1, t_d=.01 diagnostic, the
two-cell ring K2 and K4 operator comparisons differ by at most
1.22e-17, and independently obtained exact low spectra differ by at most
2.67e-15. The largest eigenpair residual is 6.46e-15. Halving lambda
from .1 to .05 reduces the fourth-order approximation error from
3.1060e-9 to 4.8421e-11, a factor 64.15 consistent with the expected
sixth-order leading remainder.

This numerical success does **not** turn that two-cell spectrum into a
bulk two-mode measurement. The two oriented ports share the same pair
of cells. Their full nonscalar second-order cross term has norm
1.9735769e-4, about 1,189 times the leading open-bond hopping norm
1.66001e-7. Opposite source channels can connect without conversion:
source (XA,B) on one oriented edge and (A,XB) on the other carry the
same species assignment. Thus short-ring winding already changes the
operator at order lambda squared. These terms must be retained in the
literal two-cell comparison, but their Fock degrees are not estimates
of bulk interaction strength.

For three or more cells distinct port edges create distinct charged-head
patterns and cannot return to the vacuum code in two insertions. The
first useful many-cell second-order comparison is therefore M=3 using
the full open-pair K2 tensor, with identical microscopic coefficients
at all sizes. Fourth port order still needs connected three-cell terms.

The complete two-cell ring comparison retains all 16 logical Fock states.
Its period-three microscopic cell contains two payload bits but still
has nine physical states per site. Neither this checkpoint nor its
sixth-order residual scaling establishes sector selection, thermodynamic
criticality, a Virasoro central charge, or arbitrary-c behavior.
