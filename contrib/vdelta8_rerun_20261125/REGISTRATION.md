# Registration (2026-11-25, 15:15, before any L = 128 or 256 entropy of the new bond was complete)

Bond: H = sum_j [ (XX - YY)/2 + (XY - YX)/32 + 2 ZZ ]_{j,j+1} - 3.8801 sum_j Z_j, open ends, field on every site.
V/Delta = 8, t2 = Delta^2/2V = 1/16 = 2D. Field from three L = 128 even runs (chi = 192, n_mid = 0.1657, 0.2018, 0.2323 at
mu_eff = -2.19, -2.16, -2.13), least-squares line to n_mid = 0.1957 gives mu_eff = -2.1638, h_z = -3.880119, rounded to -3.8801.
It is then fixed for every L and both parities.

Estimator: REPORT 9.212 (ana_obc.py). Sbar = mean of S(l) over |l - L/2| <= L/8, Xbar the same mean of (1/6) ln[(2L/pi) sin(pi l/L)],
c(L1 -> L2) = (Sbar2 - Sbar1)/(Xbar2 - Xbar1), per parity. Largest chi = 768.
Filter (ofd.py): last sweep at the final chi has |dE| < 1e-8 |E| and |dS_mid| < 1e-4. Extra: |Sbar(768) - Sbar(512)| <= 0.01.

Verdict rule, applied to c(128 -> 256) with all four states passing the filter:
 A. "c = 2 within the control spread" if both parities lie in [1.70, 2.30] (the c = 2 control reads 1.89 and the V/Delta = 40
    anchors 2.00 to 2.13 at these sizes, +-0.2 around that span), and the drop from c(64 -> 128) is not larger in either parity
    than that of the V/Delta = 40, n = 1/8 anchor (2.90 -> 1.87).
 B. "clearly below 2 and falling" if both parities read <= 1.6 and both are below c(64 -> 128) by at least 0.3.
 C. undecided otherwise.
Locking diagnostics reported besides c: pair exponent and K_c (frozen C193 estimators) against L, pair momentum, and the
second cumulant of the total particle number per site against L (grows with L beyond the virtual-pair background if a
number-changing term is relevant).

## Addendum (2026-11-25, 17:52, after the L = 64 and 128 anomalous correlators, before any L = 256 correlator exists)

anom4.py measures A2 = <D_i D_j> and N2 = <D_i^dag D_j>, D_j = sp_j sp_{j+d}, for pairs (i, j) centred on the chain, and
R4(r) = |pi harmonic of connected A2| / |pi harmonic of connected N2|. At L = 128 (even sector, d = 2) R4 = 0.29, 0.39,
0.61, 0.85 at r = 8, 16, 32, 64. Two readings:
 (a) boundary pinning only: the open ends pin the pair phase (Dirichlet for the charge phase), and with emergent particle
     number in the bulk R4 = sin(pi r / 2L)^eta_pair, eta_pair ~ 0.6, a function of r/L. Prediction for L = 256:
     R4 = 0.17, 0.25, 0.38, 0.57, 0.81 at r = 8, 16, 32, 64, 128 (L = 128: 0.25, 0.38, 0.56, 0.81).
 (b) bulk locking by a relevant charge-four term: R4 at fixed r does not decrease with L, and grows like r^(2 - x4).
Rule: (a) if R4(L = 256) at r = 16 and 32 is below its L = 128 value by at least 30% in both parities (d = 2); (b) if it is
not below by more than 10% in both parities; otherwise unresolved.
