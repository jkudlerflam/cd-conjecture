# Certifying leading-band Fermi points

The checker accepts the exact terminating-decimal carrier mass, two real fields and two complex swaps of the original seven-state bond. It requires the unbiased clock, positive single-charge gap, equal real carrier walks, the antisymmetric port and the leading weak-energy convention of the physical reduction. A seven-bit cell has eight physical sites and seven one-particle bands. [Physical reduction and units](../../d7_larger_n_20261129/audit/README.md)

## Reproduction

Run these commands from this directory with Python and `python-flint==0.9.0`. Working precision defaults to 768 bits and root-bracket precision to 144 bits. Each of the four calibration cases took under 0.02 seconds on the development machine, excluding interpreter startup.

```sh
python certify.py ../chiral/input_four.json
python calibrate.py
python phase_exclusion.py
```

`certify.py INPUT.json --output RESULT.json` writes the full certificate. Supply `n` as an integer, `mass`, `mu` and `eta` as decimal strings, and `kappaL` and `kappaR` as pairs of real and imaginary decimal strings.

## Complete root count

**[Proved for each successful certificate.]** Write $R=(2aI-\operatorname{Adj}(P_{n+1}\square P_{n+1}))^{-1}$ and $x=R e_{(n,0)}$. Interval LU solves on the full square give $T_{ij}=-2 U_i^t R V_j$, where $U_i$ and $V_j$ restrict $x$ to row $i$ and column $j$. The exact clock weights are enclosed directly as $w_j=2\sin^2((j+1)\pi/(n+2))/(n+2)$. The diagonal of $M$ is $\mu+\eta\sum_{j>i}w_j$ and the upper nearest-neighbor entry is $\kappa_L\sum_{j>i+1}w_j+\kappa_R\sum_{j\le i}w_j$. The lower entry is its conjugate. The symbol is $h(z)=M+zT+z^{-1}T^t$.

Choose a rational point $z_0$ of the unit circle for which both $\det h(z_0)$ and $\det h(-z_0)$ strictly exclude zero. Set $z=z_0(1+iq)/(1-iq)$ and $D(q)=(1+q^2)h(z)$. Each entry of $D$ is quadratic in $q$. At $2n+1$ distinct dyadic nodes, complex Arb determinants enclose the values of the real polynomial $P=\det D$. Interpolation encloses all coefficients. The constant and leading coefficients also intersect the independently enclosed determinants at $z_0$ and $-z_0$. In particular the excluded projective point $q=\infty$ is regular.

Split the real line into two half-lines, each parametrized by $q=\pm t/(1-t)$ for $0\le t\le1$. Clearing $(1-t)^{2n}$ gives degree-$2n$ Bernstein coefficients $(\pm1)^jP_j/\binom{2n}{j}$. De Casteljau subdivision encloses every coefficient on each child interval. Descartes' rule for the interior of a Bernstein interval follows by mapping its endpoints to zero and infinity. Zero sign variations exclude roots, and one sign variation certifies one root counted with multiplicity. Each cut has a certified nonzero endpoint value. The checker returns only when these cells cover both half-lines. Sign-changing bisection then refines each disjoint bracket. This excludes hidden tangencies and certifies simplicity simultaneously.

At each crossing, $C=\operatorname{tr}\operatorname{adj}D$ is read from the linear coefficient of the characteristic polynomial and certified nonzero. Implicit differentiation gives the eigenvalue slope $dE/dk=P'(q)/(2C)$ in cell momentum and published leading-energy units. For each unordered pair with repetitions the checker encloses $z_i z_j$. A positive chord lower bound between every two distinct pairs proves that all pair sums differ modulo $2\pi$. Twelve Fermi points require 78 products and 3,003 comparisons.

## Calibration and phase exclusion

The two published six-bit inputs give ten simple crossings and 55 distinct sums each. The lower bounds on the pair-sum chord exceed 0.00063478343 at the lower mass and 0.00088026056 at the higher mass. With the same physical input tuples at seven bits, both root counts are zero. This separately reconstructs the published six-bit certificates and seven-bit transfer test. OpenAI Codex (GPT-6) implemented and ran the verifier. [Published six-bit results](../../d7_larger_n_20261129/audit/README.md) · [Earlier seven-bit transfer](../../d7_campaign_20261129/seven_bit_transfer.py)

A separate analytic test excludes twelve unit roots with both imaginary swaps unrestricted at each inherited real tuple, at all six newly found five-mode tuples, and on a positive-width box of mass and four real controls around the shortened five-mode witness. [Coefficient inequalities and exclusion proof](HARMONIC_EXCLUSION.md)

## How much perturbation preserves five modes?

**[Proved, leading symbol.]** At the shortened five-mode input, vary each of the six real weak quadratures independently by at most $3\times10^{-14}$ and the mass independently by at most $10^{-20}$. Throughout this closed box there are exactly ten simple roots, with all 55 pair sums separated by chord distance greater than $0.0026115097$. These widths are sufficient bounds. [Five-mode input](../witnesses/five_modes.json) · [Stability certificate](five_mode_stability.json)

Take disjoint circular arcs of half-width $h=0.0006$ around the ten certified momenta. At the center tuple each arc has opposite determinant signs at its two endpoints. At all 20 endpoints the smallest absolute eigenvalue exceeds $1.64505\times10^{-13}$ by the reciprocal Frobenius norm of the inverse. A change $\rho$ in each weak quadrature has operator norm at most $(2+2\sqrt2)\rho$. Indeed the diagonal perturbation is bounded by $2\rho$, and the two nonnegative swap weights at each upper-diagonal entry sum to at most one.

For the mass perturbation, $R'=-2R^2$ and $x=Re_{(n,0)}$. Each source-restriction matrix has norm at most $\|x\|$ and its derivative has norm at most $2\|R\|\|x\|$. Differentiating the three factors in the transfer therefore gives $2\|T'\|\le24\|R\|^2\|x\|^2$. The known path eigenbasis bounds this by $495315$ on the mass interval, with the largest resolvent and corner-vector norms attained at its lower endpoint. The combined symbol perturbation is below $1.499\times10^{-13}$. Weyl's inequality preserves the endpoint determinant signs, so each arc retains a zero. The larger six-mode exclusion covers this box; reciprocity of the degree-fourteen Bloch polynomial pairs off-circle roots and makes the total unit multiplicity even. Thus at most ten unit roots are possible, making each of the ten zeros simple. Each product of two root phases moves at most $2h$ in chord distance, and the minimum separation between two products decreases by at most $4h$. Run `python five_mode_stability.py` to reproduce the bounds. [Endpoint verification](five_mode_stability.py) · [Six-mode exclusion](HARMONIC_EXCLUSION.md)

## Ordered bands and the physical cell selector

`python check_member.py INPUT.json` counts positive and negative eigenvalues at each root. The Hermitian matrix $D(q)$ has a simple zero. If $\det(\lambda I-D)=\sum_{j=0}^n c_j\lambda^j$, its other $n-1$ eigenvalues are the nonzero real roots of $\sum_{j=1}^n c_j\lambda^{j-1}$. The script encloses these coefficients on the root bracket. It checks that the Descartes upper bounds at positive and at negative argument add to $n-1$, so both inertia counts are exact. The number of eigenvalues below zero is the zero-based index of the crossing band.

The same command tests the eight-site cell selector with walk amplitude one, head chemical potential $\nu=5/3$, conversion $g=10^{-6}$, port $\lambda=10^{-6}$, active-head gap $\Delta=a-2\cos(\pi/9)$ and illegal-pair penalty $K=0$. The physical weak scale is $\tau=\lambda^2 g^2w_0^2$. For a successful result, the published sector comparison selects the union of translated eight-site tilings on every periodic ring of length divisible by eight, with the reported positive margin per wrong cell. The ten-crossing certificate still concerns the leading one-particle symbol within that sector. [Nonzero-port selector theorem](../../d7_campaign_20261129/NONZERO_PORT.md)
