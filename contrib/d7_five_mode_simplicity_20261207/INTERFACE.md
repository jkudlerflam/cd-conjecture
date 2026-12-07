# Original seven-bit five-mode inputs for transfer tests

**December 7.** The three rows use the original seven-state bond, mass exactly 1.88619, eight-site cells, the unbiased W clock, equal signed unit walks, opposite ports and $K=0$. Literal weak coefficients below are multiples of $\tau=\lambda^2g^2[(2/9)\sin^2(\pi/9)]^2$. Take $\mu=u_R$, $\eta=u_L-u_R$. The last two columns are imaginary coefficients in units of $10^{-9}\tau$.

| Original physical input | $u_L$ | $u_R$ | $\mathrm{Re}\,\kappa_L$ | $\mathrm{Re}\,\kappa_R$ | LL imag. | RR imag. |
|---|---:|---:|---:|---:|---:|---:|
| [33 decimal places, 3.33× lower spread](tied_input.json) | .0553056 | −.315013611 | .027489361 | −.20009373 | 10 | −50 |
| [Same quadrature count, 2.67× lower spread](single_phase_input.json) | .055305655 | −.31501413 | .0274893824 | −.20009406 | 0 | 8 |
| [Smallest spread, approximately 5× lower](strongest_input.json) | .055305634247 | −.3150139351261 | .02748937565521 | −.2000939374705 | 15 | −80 |

All three have ten simple fifth-band crossings and 55 distinct unordered sums at seven bits. The tied input has minimum speed $>8.73401\,10^{-11}\tau$ and minimum pair-product chord $>.00993591$. The short single-RR alternative at the original $3\,10^{-9}$ phase uses only 32 real decimal places and is faster, with minimum speed $>2.80275\,10^{-10}\tau$. Applying an input at eight or more bits requires recomputing the physical grid, clock, unit roots, slopes and pair sums. [Short input](short_input.json) · [Full comparison](README.md) · [Independent point checks](audit/README.md)

For other cells, the even ten-unit-root factor gives a useful necessary Vieta bound with a self-inversive residual of degree $2n-10$ if the transfer is nonsingular. At $n=7$ the residual quartic gives explicit bounds over the entire phase plane and a quantified obstruction to deleting a swap. The method needs new coefficients for each cell size. [Quartic proof](sparse/README.md#ten-unit-root-condition) · [Coordinated phase search](phases/README.md)
