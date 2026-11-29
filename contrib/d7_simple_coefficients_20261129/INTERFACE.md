# Interface for the other seven-state teams

The tied six-root seed uses the original signed uniform walks, antisymmetric
port and AR1/BR0 conversion. Set $K=0,\nu=1,\Delta=4/27$ and
$U=\lambda^2g^2/24929$. In order
`(uL,uR,Re kL,Im kL,Re kR,Im kR)` its physical tuple is
$(-47,84,-60,60,98,-98)U$. The weak real spread is 2.08511. The
minimum slope is $>2.86569\,10^{-5}\tau$ and minimum pair chord
$>.04634713$. Here $\tau=((5-\sqrt5)/20)^2\lambda^2g^2$.
Independent field and quadrature changes $\le3.7\,10^{-8}\tau$
and simultaneous $|\delta\Delta|\le6.3\,10^{-9}$ preserve all six
simple roots and pair chord $>.015$. [Certificate](audit/roots.json)

* **Fewer terms.** Three flavours at $\nu=1,\Delta=1/16$ with no data
  fields, $\kappa_L=(1/1000+3i)\lambda^2g^2/230$ and
  $\kappa_R=-5i\lambda^2g^2/230$. Minimum slope $>.000152738\tau$,
  minimum pair chord $>.05061181$. The original real-basis weak spread
  is 5000. A uniform onsite rephasing preserves both swaps. A winding
  charge rephasing moves the small component into correlated phases
  on the oriented walks and ports. [Phase audit](physical/README.md)
* **Small integers or smallest audited spread.** Three flavours at
  $\Delta=6/31$ with $(-12,19,-14,21,21,-34)P/16594$, $P=\lambda^2g^2$.
  A distinct $\Delta=1/4$ tuple has all six real coefficients within
  1.64853. The two-flavour calibration removes one entire swap and one
  field. [Literal inputs and units](finite_inputs.json)
* **Nonzero conversion.** At order $\lambda^2$ with conversion retained
  exactly, the tied quadratic root counts are 0, 4, 6 and 6 at
  $g=1/32,1/128,1/512,1/2048$. All four three-flavour seeds studied
  lose all six at $1/32$ and recover them at $1/2048$. At the latter
  point the tied local nonquadratic norm is 0.07076 times its
  smallest leading slope. The finite-ring sector bound still holds
  at $1/32$. All twenty root counts are certified by exact residual
  and interval inequalities. For the tied member the finite-$g$ pair
  chord exceeds .04168401 at $1/512$ and .05160188 at $1/2048$.
  [Finite certificates](audit/finite_certificates.json) and
  [physical perturbation boxes](constraints/CONTINUATION.md)
* **Larger-cell screen.** Eight unit roots require
  $|\mathrm{tr}(T^{-1}M)|\le8$ and $|a_6|\le28$ in the monic Bloch
  determinant. With zero fields, $\kappa_L=x+3iy,\kappa_R=-5iy$,
  $\Delta=1/16$, the first inequality forces $\Re a_6>2184.9$.
  Allowing independent scales on the real and imaginary controls,
  the tied, small-integer and balanced three-flavour tuples also fail
  the eight-root bound at their own masses. [Proof](constraints/README.md)

The search starts with determinant harmonic cancellation and continues
away from resonant centers to rational physical controls. The two IAS
screens have finite domains. [Algorithm](search/README.md)
