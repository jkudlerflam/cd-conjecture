# Cd63b progress

Complete. The final constant is \(2\sqrt2\,\pi+4(\sqrt2-1)<11\) on
the closed strip. See RESULT.md for the statements and commands, and
PROOF.md §§2 to 8 for the finite-ring proof. The appendix gives a
second argument by counting and the fixed-filling bulk comparison (A6).
All four check scripts passed. The entries below follow the work in
order, including earlier bounds and smaller test sets.

Working in the supplied directory, offline and alone. I read the finite-ring proof in `_Cd62_PROOF.md` and the counting and energy estimates in §4.6 of `_C200_PROOF.md`. The spin conventions and both oriented bonds at length two are as in the task.

For the target strip the scattering kernel has mass \(q=1-2\eta/\pi\le 1/2\). Clamping a counting function to the occupied levels is 1-Lipschitz. The midpoint error of the discrete count is at most \(1/(2N)\), so comparison to the continuous count costs at most \(1/[2N(1-q)]\le 1/N\). This should allow a direct energy estimate with explicit constants by the method in C200.

I am also checking a shorter route through the finite Gaudin equation. The pointwise half-line condition from Cd62 fails, but on this strip the unnormalized scattering kernel is log concave. The issue is how to control the extra term from dividing by the driving density. Numerical checks and a complete proof are pending.

A cancellation avoids the density cutoffs of C200. Write \(\delta\) for the discrete minus continuous cumulative count, \(z,Z\) for their counting functions, and \(u=z-Z=T*\delta\). In the dressed energy identity, replacing \(Z'\) by \(z'\) gives a term \(\int v\delta u'\). The kernel \(T'\) is odd. Symmetrization bounds this term by \((q/2)\|\delta\|_\infty^2\operatorname{Var} v\). The moving boundary is a derivative of the remainder after linearizing a primitive of the clamp. I am checking the signs and a short proof of the continuum velocity variation bound.

The bulk derivative in C200 (I4) has a sign. Write the full-line density as \(w\propto\mathrm{sech}(bx)\). On the occupied interval, \(R a^{(k)}=w^{(k)}-R T_{\rm out} w^{(k)}\) for \(k=0,1,2\). On subtracting the tails, the term \((R a')^2-r R a''\) stays nonnegative. The additional linear term in the normalized square is proportional to the tail average of \(\tanh(by)[\tanh(by)-\tanh(bx)]\), nonnegative since \(|y|\ge |x|\). I will bound the remaining endpoint terms and check whether the same argument gives monotonicity.

The count bound implies all roots lie in the continuum interval. With levels shifted to \((j-1/2)/N\), the counting functions differ by at most \(q/[2N(1-q)]\le 1/(2N)\). Thus the cumulative difference is zero outside. On the interval \(H=\delta u-\delta^2/2\) is continuous even at a root, by the midpoint rule, and \(H'=Z'(\delta-u)+\delta u'\) between roots. This eliminates all exterior velocity estimates.

First complete bound on paper. The two energy terms cost at most \((1/8+1/4)\operatorname{Var}v/N^2\) per site. The positive bulk term in the velocity derivative leaves at most \(v(Q)q/[2(1-q)]\) of downward variation on the positive axis. Thus \(\operatorname{Var}v\le 4\pi J\sin\eta/(1-q)\le 4\sqrt{2}\pi J\). Doubling and adding the twist gives \(K=(15/2)\sqrt{2}\pi+\pi^2/4<36\). I am checking simplifications and possible improvements before writing the final proof.

A second approach may improve the constant. For the paired roots in Cd62 set \(U(x)=\int_x^\infty \sigma\), where \(\sigma\) is the discrete counting density. On this strip \(\sigma'\ge-2\sigma\), so \(e^{2(y-s)}\le U(s)/U(y)\) for \(y\le s\). The ratios on the right are fixed by the paired levels. I am testing an averaged version of the failed half-line kernel inequality using this spacing bound.

For a cut just after a root, enumerate from the right starting at index \(j=0\). Let \(\rho=N U(y_j)\), \(\rho_k=N U(y_k)\), and \(S=\sum_{k\ge j}(\rho/\rho_k)^2\). For the even index of a split pair, \(S\le\rho+3\beta/2\) with \(\beta\in[1/2,1]\) its level offset. For the odd index, \(S\le 3\rho/2\). These follow by integrating the convex function \(1/t^2\) over each subsequent pair. It remains to give a short hand check of the scalar inequality that turns these sums into a bound for the kernel.

The averaged inequality closes. With \(d=-\cos(2\eta)\) and \(t\ge1\), a polynomial certificate gives
\[
t\left(2+\frac{t}{t+d}-\frac{4t^2}{t^2+2dt+1}\right)\le \frac{33+25d}{32}.
\]
Multiplying by \(\sin(2\eta)/\pi\) bounds the right side both by \(2/5\) and by \(2(1-q)/3\), as needed by the two paired sums. The integrated loss in the Gaudin argument is at most \(1/2\). This gives \(K=4\pi+\pi^2/4<16\). I am auditing the factors, the dependence on the split parameter and the endpoint cases.

Using only the positive or negative variation on the disjoint paired intervals sharpens the sector bound to \((3\pi/2)J\sin\eta\). The maximum principle puts both endpoint velocities in \([-2\pi J\sin\eta,2\pi J\sin\eta]\), so each one-sided variation is at most \(6\pi J\sin\eta\). The resulting full bound is \(3\pi+\pi^2/4<12\). I am preparing the numerical checks. For large spin matrices I will use a free-chain lower bound to skip sectors that cannot minimize at the sampled fields.

The spin-basis check passed for 102 pairs of rings at every short length from 2 through 12. The largest observed \(Q_L\) was \(2.343145750508\) at \(L=2\), zero field, zero phase and \(\Delta=0\). For \(2L>16\) the sample is concentrated near saturation. The free-chain lower bound excluded the sectors omitted from diagonalization. The largest matrix had dimension 42504.

The Bethe check passed 108 comparisons to independent spin-sector eigenvalues and 234 sector doublings up to 512 against 1024 sites. The first run stopped at a residual assertion because a small Newton step alone allowed early termination. The solver now requires both a small step and a small residual. The rerun gave a largest counting residual below \(2\cdot10^{-14}\) and an energy discrepancy below \(2\cdot10^{-13}J\) in the spin comparisons. The next steps are the exact arithmetic check and the proof writeup.

The exact polynomial identity check passed. Two refinements require only the existing estimates. When \(c=\cos\eta\le1/3\), the coefficient \(2\) of the kernel excess can be increased to \(9/4\), since the positive part of \(t(1-2t^2/(t^2+2dt+1))\) is at most \(1/2\). This gives \(L|F_{2L}-2F_L|\le\sqrt2\pi J\) uniformly after using \(\sin\eta\le 2\sqrt2/3\) on the rest. The twist trial state costs at most the XX kinetic norm in the chosen sector times \(1-\cos(\pi/(2L))\). These give \(K=2\sqrt2\pi+4(\sqrt2-1)<11\). I will apply these refinements to the scripts and proof.

The refined bound passed all three scripts. I added the threshold \(c=1/3\) and a point just above it to the Bethe grid. The final sample has 288 spin-sector comparisons, 312 doublings and 1560 split configurations. The exact check uses rational interpolation for the polynomial identity.

Sections 1 to 6 of PROOF.md now contain the eigenvalue identification, the Gaudin variation argument, the paired sum and the polynomial estimates. The proof uses only finite roots. I am completing the summation at a cut, the twist and the independent spin check.

The direct proof through §9 is complete. For the alternate bound recorded above I am adding an appendix with all continuum steps. Its full-line density identity follows by integrating the density times a single coth on a rectangle of height \(2(\pi-\eta)\). The direct proof of (1) does not depend on that appendix.

The appendix is complete. It proves the uniform count estimate (A1), the continuous remainder identity (A2), the sign in the velocity derivative (A4) and the single-ring error (A5), including half filling. I am checking both proofs independently of the script outputs and preparing RESULT.md.

The expanded spin run now covers every inequivalent sector through 18 sites, with additional phases near compatibility at every length. All 126 ring pairs passed. At 20, 22 and 24 sites the fields are near or above saturation and (22) excludes the larger sectors. The independent quadrature check passed for 50 cases. It includes the sharpened single-ring estimate (A6), obtained by telescoping the direct result and using (A5) for the limit. RESULT.md records the final script invocations and sample sizes.

Final audit. The proof includes the field cancellation, the scale optimization, the XX kinetic bound for the twist, the failure of the individual half-line inequality and the repeated-root and empty-sector cases. The scripts parsed and the mathematical delimiters balanced. All work stayed in this directory, with no network access.
