# Claims and audit status

1. **[Checked literal structure]** Physical d=9, Hermitian one-site-TI
   nearest-neighbour extension; exact boundary-pattern, head-number and
   charge conservation. Independent local-rule assembly checks 6642
   transition contexts. Physical d is never replaced by an encoded dimension.
2. **[Numerical, independently checked]** Complete two-cell n=2 Fock spectra,
   K2/K4 coefficients and sixth-order remainder scaling agree between
   independent assemblies, resolvents/wave recursion and polar constructions.
3. **[Numerical, independently checked conventions]** On n=2,M=3,L=9,
   all 84672 even-sector states and all 64 code states are retained. Final
   polished literal-versus-full-K2 errors are 1.90780329e-11 and
   1.18960846e-12 at lambda=.1,.05; observed exponent 4.00335. Residuals,
   Gram conditioning and limits are in [RESULTS.md](RESULTS.md). The smallest
   spacings and sub-percent gap corrections are not resolved under the
   stated 100-times-residual diagnostic floor. No c extraction.
4. **[Proved, independently checked finite sector]** At the stated rational
   diagnostic parameters, the full 216000-state three-cell selected tiling
   has exactly 64 low states, all even parity. Disjoint port supports give
   norm sqrt(2); rational clock/Gershgorin bounds and min–max give positive
   auxiliary gaps >.0264/.0971. [Proof](auditor/THREE_CELL_PARITY.md).
   This does not compare other tilings or prove thermodynamic selection.
5. **[Refuted shortcut, independently checked]** The old D2,td=.08
   coefficient-test point has no intended leading Fermi crossings at zero
   or chi=.2 readout. It remains valid as a coefficient diagnostic. This
   is not a refutation of the all-n family at its different parameters.
6. **[Numerical, independently checked]** The periodic M2 cross-port
   second-order winding correction dominates the local hopping scale.
   A sum of two open-bond coefficients is not the M2 coefficient. Periodic
   Jordan-Wigner parity terms are not reclassified as local interactions.
7. **[Numerical finite selection comparisons]** At identical L6 couplings,
   all parities of the n2/M2 tiling beat the tested n1/M3 and n5/M1 live
   tilings; inert headless sectors are nonnegative. Other tilings remain
   untested. Actual q=.5,w=.8,Delta=.5 do not meet the older global selector.
8. **[High-precision finite-order result]** Exact-in-g local K2 retains all
   Fock sectors, agrees at 60/80 digits after scalar subtraction and with
   literal assembly. Team C's two empty-vacuum quadratic roots become four
   under an independently reproduced leading-free-sea Wick reorganization
   of the retained quartic. Higher K2 degrees preserve this diagnostic.
   This changes no physical coupling and is not an interacting ground-state
   self-consistency, exact self-energy or all-scale RG theorem.
9. **[Source correction, independently reproduced]** Explicit mpmath
   endpoint indices repair the old high-precision source; both historical
   70-digit root records are reproduced exactly. Historical data and the
   analytic proof were preserved. Unchanged and corrected runs are archived.

No new arbitrary-n CFT theorem, microscopic compact unitary Virasoro c,
thermodynamic global-sector selection, or transfer to the original d=10
mobile model is claimed. Independent agent auditing is not human review.
Team C's D8 selector-compatible point remains a separate coefficient
calculation with physical scales near 1e-32, unsuitable for raw double ED.
