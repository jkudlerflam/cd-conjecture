# A determinant test for searching for many Fermi points

**[Proved and checked on the finite seven-state members]** Write $D(k)=d_0+2\operatorname{Re}\sum_{q=1}^n d_q e^{iqk}$ for the determinant of the physical leading symbol. For a candidate harmonic $r\ge1$ with $d_r\ne0$, define

$$
A_r=\frac{|d_0|+2\sum_{q\ne r,\ q\ge1}|d_q|}{2|d_r|},
\qquad B_r=\frac{\sum_{q\ne r,\ q\ge1}q|d_q|}{r|d_r|}.
$$

If $A_r<1$, the normalized determinant alternates signs at the $2r$ extrema of its $r$th harmonic, hence has at least $2r$ distinct sign-changing roots. With $r=n$, the total degree of $z^nD$ forces exactly $2n$ simple roots. For any $r\le n$, the stronger $A_r^2+B_r^2<1$ gives exactly $2r$ simple roots. Indeed every zero lies in one of the $2r$ arcs where $|\cos(rk+\arg d_r)|\le A_r$. On each arc the leading derivative has a constant sign and magnitude at least $r\sqrt{1-A_r^2}$ in normalized units. The other derivatives together have norm at most $rB_r$. There is exactly one transverse zero in each of the sign-changing intervals.

| Source | $(n,r)$ | Upper bound for $A_r$ | Upper bound for $B_r$ | Exact count |
| --- | ---: | ---: | ---: | ---: |
| First four-flavour point, $a=2$ | $(4,4)$ | 0.955 | degree suffices | 8 |
| First chiral six-flavour point, $a=2.036580773717873$ | $(6,5)$ | 0.741 | 0.102 | 10 |
| Second chiral six-flavour point, $a\simeq2.5665254482$ | $(6,5)$ | 0.840 | 0.015 | 10 |

At $n=4$ the [initial literal parameters](inputs/n4_initial.json) give $d_4=\det T$. The sum of all other amplitudes divided by $|d_4|$ is below 1.910, and the values at $k=j\pi/4$ alternate signs exactly. An independent direct-grid/permutation computation agrees with every rational Fourier coefficient. [Script](harmonic_witness.py) · [Results](n4_harmonics.json) · [Independent reconstruction](audit/checks.json)

For the two six-flavour calculations we reconstruct $T$ from the original real path by the [companion method](COMPANION.md). We round $T$ and the onsite matrix to dyadic rationals on mesh $h=2^{-256}$. The exact clock weights are $(2-\sqrt2,2,2+\sqrt2,4,2+\sqrt2,2,2-\sqrt2)/16$. Truncating $\sqrt2$ to this mesh incurs error less than $h$ in every partial clock sum. Including the rounding of the two hopping entries and both onsite quadratures, each physical-symbol matrix entry differs from its approximation by at most

$$
e=h[4+|\eta|+|\operatorname{Re}\kappa_L|+|\operatorname{Im}\kappa_L|+
|\operatorname{Re}\kappa_R|+|\operatorname{Im}\kappa_R|].
$$

Take $M$ to bound absolutely every exact and approximate matrix entry over momentum. Telescoping each of the $n!$ determinant monomials gives uniform determinant error at most $n! n e M^{n-1}$. Integrating against a unit-modulus exponential gives the same bound for every Fourier coefficient. We recover the approximate symbol's coefficients *exactly* by rational-circle evaluation and rational polynomial interpolation. The final amplitude bounds use outward rational square-root rounding. The two determinant-error bounds are below $3.80\,10^{-79}$ and $1.34\,10^{-86}$ respectively. The independently computed root counts agree with Team A's projective-chart certificates. [Script](n6_harmonics.py) · [Output and source hashes](n6_harmonics.json) · [First physical input](../d7_larger_n_20261129/audit/input_n6_chiral.json) · [Second physical input](../d7_larger_n_20261129/audit/input_n6_high_mass.json)

A diverging sequence of harmonic indices with $A_r<1$ would suffice for a growing number of sign-changing Fermi points. A regular scalar-field choice inside a strict sign-alternating region gives transverse level crossings because the finitely many real-analytic band branches have a full-measure set of regular energies. Identical branches then contribute their branch multiplicity. Direct simple determinant zeros follow from $A_r^2+B_r^2<1$. A many-mode construction still needs such estimates along an unbounded sequence of cell lengths with the six physical controls, and the microscopic interacting problem needs separate thermodynamic matching.
