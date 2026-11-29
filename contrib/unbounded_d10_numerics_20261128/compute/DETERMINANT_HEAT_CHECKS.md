# Short-time integration and residue-sector gap checks

2026-11-28. **[Tiny numerical validation, with an exact finite combinatorial
recursion.]** This extends `DETERMINANT_ROUTE.md` without claiming a
large-N integral. Every material momentum of N=V=4 and N=V=6 is retained.
No same-grid particle-hole truncation is introduced.

`determinant_heat.py` integrates the root-filtered determinant kernel on
0<=tau<=4 using float64 quadrature. The remainder is supplied from the
complete tiny Bethe spectrum:

```
tail(T) = sum_beta weight_beta exp(−T gap_beta)/gap_beta.
```

The short-time integral plus this **enumerated exact-spectrum tail**
agrees with the dedicated auditor's independently constructed gap-bath
resolvent to 8.61e−15 at every tested momentum. This checks the integral
normalization; it does not solve the large-time algorithm problem or
provide a scalable tail evaluation. The run takes about 0.044 seconds
and never constructs a larger bath than the already validated tiny cases.

There is a separate dynamic-programming route to the smallest allowed
energy at each q. At prefix k, cardinality m and residue r modulo L,
keep the two lowest subset-path energies. The update combines

```
not taking k: DP[k−1,m,r],
taking k:     epsilon_k + DP[k−1,m−1,r−k mod L].
```

The two lowest values of that disjoint union suffice. After k=L−1,
use cardinality N and residue r_ell. For ell!=0 the lowest energy gives
the sector gap above E_0. For ell=0 the ground subset is unique; the
second subset-path energy gives the first excitation even when excited
levels are degenerate. The recursion is exact for exact input energies,
with polynomial time and storage. Its float64 implementation agrees
with complete Bethe enumeration within 2e−14 in all tested sectors.
These numerical energies are not interval certificates.
A separate implementation in `../theory/heat_kernel_gaps.py` now
certifies the N4/N6 sector gaps using rational trigonometric enclosures
and a ground-subset exclusion flag; the auditor checks their sector
identification independently. This does not upgrade the floating gaps
in this script into certificates or supply large-N kernel integration.

For any proved positive sector gap delta and positive spectral kernel K,

```
0 <= tail(T) <= K(T)/delta
              <= K(0) exp(−delta T)/delta.
```

Thus a stable evaluation of K(T) and a rigorous energy enclosure would
supply a controlled tail. The inequalities are exact; substituting the
current floating DP gaps produces only diagnostics. In particular,
these are finite-volume, q-dependent gaps, not a uniform bath gap.

The output also records three different sources of loss of precision:
the largest estimated condition number of B_s, amplification from the
complex roots-of-unity sum, and the q=0 connected-ground subtraction.
At N6,q=pi,tau=16, the true kernel is about 1.4345e−17, while naive
float64 filtering is wrong by about 4.2e−5. The auditor's separate
Decimal-complex implementation at 50 and 80 digits recovers selected
tau=16 kernels, including this case, with relative precision change
below 1.1e−20 across its four checks (1.86e−22 for N6,q=pi).
That establishes arithmetic failure of the naive evaluation
on these tiny cases, not failure of the determinant identity.

The independent derivation and precision check live in the parent
`theory/` and `audit/` folders. A compatible N20 response would still
require a validated choice of precision, quadrature, cancellation control
and spectral tail. No N20 integral, uniform susceptibility theorem,
finite-J selector theorem or microscopic CFT claim follows here.
