# Summary for campaign coordinator

**Campaign date November 28, 2026; Team A second audited checkpoint.**
A literal Hermitian one-site-TI NN Hamiltonian on **seven physical
states** now has exact **n=2 and n=3 finite leading-band certificates**.
Physical states are `L0,L1,R0,R1,W,A,B`. The new ingredients are actual
LL/RR bit swaps and L1/R1 fields, with a small complex swap component.
The first audited checkpoint is pushed in **9054e32d**; this summary
records the completed, independently checked n=3 follow-up.

At n=2, matched complex swaps use four real weak controls. At n=3,
independent complex LL/RR coefficients use six real controls on the
**same operator supports**: still 11 Hermitian transitions / 22 directed
off-diagonal matrix units. No extra state, range, or WR1 projector is
used. This is a change of independent couplings, not a claim for the
original matched four-control subfamily.

The independently certified symbols have four and six simple Fermi
points and all ten and 21 unordered pair sums distinct. Independent
chord margins are >1/4 and >1/40. The n=3 six crossings all belong to
the top Bloch band; they supply three left/right pairs, not three
separately crossed orbital bands. Physical slopes use orthonormal code
states. Their smallest magnitude falls from 7.56e-4 at n=2 to 1.21e-6
at n=3 in the appropriate leading energy unit.
Conservative independent-control boxes are also certified at fixed
carrier mass: halfwidth 1e-6 at n2 and 1e-13 at n3. The latter was
independently recomputed. These are sufficient boxes, not statements
of necessary fine-tuning and not microscopic finite-coupling budgets.

Two IAS pilots completed, were monitored, fetched and verified:

- **17797326**, d8 n=2,3: full-Fock Gaussian/quartic matching passes,
  but the asymmetric fixed tuple has a large onsite term. A direct
  Hermitian norm bound excludes zero roots; ill-conditioned generalized
  roots are explicitly not the evidence. This is no family-wide no-go.
- **17797354**, d7 n=3: all 64 payload occupations; Gaussian residual
  4.34e-19, quartic reconstruction residual 8.68e-19, actual leading
  onsite term <=2.17e-19. T/alpha⁴ agrees with independently derived
  rational coefficients to 1.05e-17. Both jobs used one CPU/2 GB and
  elapsed one second, exit 0:0. **No Team A IAS jobs remain active.**

The n=2 reciprocal control is unstable in its tested leading RG:
D−Y≈−0.663625 g². This is a matched generated-interaction result, not
an inference from pair-sum failure. Its chiral repair has different
momentum conditions. No result from the distinct d9 resonant seed or
modified all-n d9 model was transferred.

Simplicity remains a material issue. Weak complex matrix-unit magnitude
ratios are about 2.04 and 2.55; in the stated real Hermitian-quadrature
basis they are about 133.54 and 28,965, exposing the small imaginary
parts. The full model also separates walk, conversion, port and the
lambda² alpha⁴ g² background scale. No fully budgeted moderate-ratio
finite microscopic CFT point is supplied.

SELECTION.md gives an independently checked global **zero-port**
selector, including headless/illegal competitors and a uniform active
gap, for compatible rings. It applies to both independent-swap seeds.
**Arbitrary n, nonzero-port ground-sector selection, volume-uniform
matching, dressed momentum/velocity budgets and compact-CFT identification
remain open.** These two finite d7 members do not establish unbounded c,
or supersede the modified d9 all-n leading-band theorem. Both intended
finite central charges are below d−1 if their unproved IR hypotheses hold.

The explicit arbitrary-n target is the six-control family
`M_ii=mu+eta p_i`, `M_(i,i+1)=kappa_L ell_i+kappa_R r_i` with actual
unbiased-clock profiles and the corresponding scalar hopping T_n.
One must produce a coefficient sequence giving 2n simple, separated
roots within this restricted space. For n>=4 it cannot implement an
arbitrary tridiagonal M. This limits a proof method, not every possible
band pattern. The next discriminating finite test is n=4 with the
complete self-energy and physical velocity budget.

Primary reusable artifacts: `candidate_checks/README.md` and
`exact_seed7_n3.py`, `independent_audit/N3_AUDIT.md`,
`compression_rules/bond7_chiral.py`, `SELECTION.md`, and
`verify_pilots.py`. Team B independently reproduced the n2 scalar
symbol/physical controls/root certificate in its own folder; its
thermodynamic caveats agree with this report.

Worker launches and actual identifiers are recorded in PROGRESS.md:
`/root/compression_rules`, `/root/candidate_checks`,
`/root/independent_audit`, each explicitly `gpt-6-astra` / `max` /
`fork_turns=none`. Manager chat `01a22488-5fd9-74f3-8795-02ff66ebf9a1`.
No shared root summary or campaign registry was edited by Team A.
