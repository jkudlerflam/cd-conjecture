# Seven-state coefficient simplification

November 29, 2026, first exchange. Unit unbiased walks for W and B, the original
signed A walk, conversion `AR1 ↔ BR0`, and the antisymmetric two-channel WW
port. Seven physical letters. All energies below are in units of the walk.

* **Three-flavour candidate, numerical check.** Set the head cost
  `nu=1`, active increment `Delta=1/16`, and illegal-pair penalty `K=0`.
  Write `U=lambda^2 g^2/230`. Both data fields vanish. In the upper-band
  diagonal convention of the original seed, use
  `kL=(1/1000+3i) U`, `kR=-5i U`.
  The reported minimum slope is 0.0001527385 in units of
  `tau=w^2 lambda^2 g^2`, where `w=(5-sqrt(5))/20`.
  The minimum chord of the 21 unordered momentum-pair products is about
  0.05061. Among weak transition amplitudes the modulus spread is about
  5/3 and the real-quadrature spread is 5000. The full microscopic bond
  contains the much smaller factor `lambda^2 g^2`. An independent literal
  reconstruction and perturbation certificate are in progress.
* **Two-flavour calibration, numerical check.** Set `nu=Delta=1/2`,
  `K=0`, `U=lambda^2 g^2/216`, one R1 field equal to U and just the
  LL swap `U(1+i/8)`. Minimum pair chord 0.24179 and minimum absolute
  slope 0.00013162 in units `tau=lambda^2 g^2/16`. Only three nonzero
  real weak quadratures, weak spread 8. Independent checks in progress.
* **Search method.** For three flavours start with two purely imaginary
  swaps and zero fields. Choose their ratio to cancel the imaginary second
  determinant harmonic, then their squared common scale to cancel the
  real first harmonic. At the resulting six-root point the pair sums
  collide. A small real component on an existing swap lifts these
  collisions. The reproducible search is in [sparse_band.py](search/sparse_band.py).
* **Filter for larger cells.** For a leading hopping T with nonzero
  determinant and onsite M, all `2n` roots of
  `det(T z^2+M z+T^t)` on the unit circle require
  `|tr(T^{-1} M)| <= 2n`. Each successive normalized coefficient is
  bounded in magnitude by its corresponding binomial coefficient. This
  gives quick necessary tests for a proposed schedule before root finding.

The first coefficients refer to finite leading symbols. The chosen
seven-state physical sectors and their interacting infrared spectra have
different verification requirements.
