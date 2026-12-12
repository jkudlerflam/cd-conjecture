# Cd63b. A doubling constant below 11

[proved] On the entire strip \(-1/\sqrt2\le J_z/J\le0\),
\[
 \boxed{\displaystyle \sup Q_L\le 2\sqrt2\,\pi+4(\sqrt2-1)<11 .}
\]
This holds for all \(L\ge2\), all real fields, both signs of \(J_\perp\),
and all DM angles, with \(J=\sqrt{J_\perp^2+D^2}>0\) and the optimized
bond half-spread \(M\) in the question. I have not determined the optimal
constant.

[proved] The supremum is at least \(8-4\sqrt2\). At \(L=2\) the XX
chain with negative real hopping and zero field has \(E_2=-J\),
\(E_4=-\sqrt2 J\) and \(M=J/2\). Both oriented bonds at length two
matter here. The small numerical ratio in the supplied report, §9.210,
concerns the neighboring strip.

[proved] Put \(c=-J_z/J=\cos\eta\) and take \(b=7/5\) for \(c\le1/3\),
\(b=3/2\) for \(c>1/3\). For the zero-field sector energies with negative
real hopping, at every \(0\le n\le L\),
\[
 L|F_{2L}(2n)-2F_L(n)|\le \pi J b\sin\eta\le\sqrt2\,\pi J.
\]
The field cancels on matching sectors. The XX kinetic minimum bounds the
twist cost, giving \(Q_L\le 2\pi b\sin\eta+2L\tan(\pi/(4L))\).
The sector eigenvalue is identified by Perron–Frobenius and analytic
continuation from XX. Bethe completeness is unnecessary.

[proved] The repair to Cd62 is an average over the actual roots.
Individual half-line integrals can exceed the Cd62 bound. The
counting density \(\sigma\) has \(\sigma'\ge-2\sigma\), so for
\(U(x)=\int_x^\infty\sigma\) and \(y\le x\),
\(e^{2(y-x)}\le U(x)/U(y)\). At the roots these ratios are fixed by the
split levels. A bound on the sum of their squares controls the integrated
excess after subtracting the scattering tails. This gives the variation
bound (11) of [PROOF.md](PROOF.md). Only the positive or negative
variation is needed on the disjoint paired intervals.

[proved] A second route in the appendix gives \(K<36\) using a cumulative
count error at most \(1/N\) and antisymmetry of \(T'\). Combining its
identification of the limiting energy per site \(e(\nu)\) with the first
proof gives the stronger single-ring bound
\[
 |F_N(m)-N e(m/N)|\le\frac{2\pi J b\sin\eta}{3N}.
\]

## Checks

[proved] Run `python3 check_algebra.py` for an exact rational check of the
polynomial identity and constant estimates in §6. The hand proof is in
the text.

[numerical] Run `python3 check_ed.py` for spin-basis exact diagonalization
at all \(L=2,\ldots,12\) against \(2L\). All 126 pairs passed, including
104 random interior bonds. The largest \(Q_L\) was 2.343145750508 at
the two-site XX point and 2.215433944835 among the interior bonds.
Through 18 sites the check includes every sector up to spin reversal
and conjugation. At 20, 22 and 24 sites it samples fields near or above
saturation and excludes sectors using (22). The largest matrix had
dimension 48620. The largest eigenpair residual was below
\(10^{-11}J\).

[numerical] Run `python3 check_bethe.py` for 288 comparisons with spin
sector energies, 312 sector doublings up to 512 against 1024 sites and
1560 configurations on the split paths. All passed. The largest
spin-to-Bethe energy difference was below \(2\cdot10^{-13}J\).
The largest sampled \(L|F_{2L}(2n)-2F_L(n)|/J\) was 1.171572875254.

[numerical] Run `python3 check_counting.py` for the appendix. The 50
quadrature checks include finite Fermi intervals and half filling. The
largest discrepancy in (A2) was below \(2\cdot10^{-15}J\) per site in
this run. The floating point checks use NumPy and SciPy and enter no proof.
