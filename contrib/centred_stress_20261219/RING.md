# Inverse-energy measurements on the interacting qubit rings

**[Numerical.]** The field and interaction contributions
almost cancel on the low states. Their relative form
factor has a large effect even at length 20. The
one-dimensional projection below greatly reduces the
largest responses. We see substantial variation with
size and Fourier mode after projection. We cannot
identify a Virasoro charge from these lengths.

## Measurements

Use all parity and momentum sectors of the periodic
four-term nearest-neighbour spin chain, with Pauli
matrices and
$$
 B_j=(19XY+13YX)_{j,j+1}/32+Z_j Z_{j+1},
 \qquad F_j=-hZ_j,\qquad H=\sum_j(B_j+F_j).
$$
Use $q=2\pi n/L$, $c_q=\cos(q/2)$ and
$R=(H-E_0)^{-1}_{>0}$. For each normalized ground
vector in its parity and momentum block form the columns
$$
 b=R\sum_j e^{iq(j+1/2)}B_j|0\rangle,
 \qquad f=R\sum_j e^{iqj}F_j|0\rangle .
$$
The files give the two by two Gram matrix on $b,f$
times $12/|n|$. The response for a column $w$ is
$12\|w\|^2/|n|$. Three choices give the following.

* Raw uses $b+c_q f$, the centred bond with equal
  field sharing.
* Site uses $c_q b+f$, giving exactly
  $12L\mathcal F_L(q)/|n|$ from [the site density](README.md#exact-microscopic-definition).
* Projected uses $b-f\langle f,b\rangle/\|f\|^2$
  for $f\ne0$, or $b$ otherwise. This minimizes over
  arbitrary complex multiples of $f$. Equivalently
  project the site column and divide its
  response by $c_q^2$ when $c_q\ne0$. Project **before**
  averaging over ground labels and momentum signs.
  In particular this is a separate observable from
  a minimum over Hermitian bond gradients.

**[Proved, finite-size symmetry.]** In each
one-dimensional ground block here the raw response
already minimizes over all real Hermitian one-site
gradients. In fact the antiunitary consisting of
complex conjugation, a uniform $Z$ rotation by
$\pi/2$, and reflection about site zero fixes $H$,
both Fourier sources and the parity and momentum
labels. Conjugation followed by rotation exchanges
$X,Y$, while reflection reverses the order of the
bond and undoes Fourier conjugation. Thus
$\langle b,f\rangle$ is real. A gradient of $Z$
adds an imaginary multiple of $f$, which cannot
decrease the norm. Gradients of $X,Y$ go to the
orthogonal parity, so they cannot lower it either.

## What changes

Mean responses over both signs and all ground labels
at the stated $|n|$. The [full table](ring_summary.txt)
includes all even lengths 8 through 20. The final two
columns there are the diagnostic combinations
$(m^2 S_m-S_1)/(m^2-1)$ for $m=2,3$, where $S_m$
denotes the projected response.

| $L$ | $h$ | $\lvert n\rvert$ | Raw | Site | Projected |
|---:|---:|---:|---:|---:|---:|
| 14 | 1.783 | 1 | 146.583 | 1101.95 | 1.088 |
| 16 | 1.772 | 2 | 2.792 | 13.193 | 0.885 |
| 16 | 1.783 | 2 | 10.978 | 264.174 | 1.257 |
| 18 | 1.772 | 2 | 1.863 | 10.412 | 0.945 |
| 18 | 1.783 | 2 | 2.085 | 40.218 | 1.144 |
| 20 | 1.772 | 2 | 0.943 | 6.837 | 0.938 |
| 20 | 1.783 | 2 | 2.863 | 77.211 | 1.247 |

Even the ordering of projected values changes with
the mode. At $L=20$ the $m=3$ values are 1.655 at
1.772 and 1.489 at 1.783. A single apparent plateau
in the second mode would be misleading. The large
site responses also caution against applying free
bounds to this interacting model.

## Reproduce

Use Python with NumPy and SciPy supporting `cg(rtol=...)`.
Run in this directory. The largest local run took about
67 seconds on one CPU for both fields combined.

```sh
python3 ring_test.py
for L in 8 10 12 14 16 18 20
do
    python3 ring_measure.py "$L" --output stress
done
python3 ring_summary.py
```

The [measurement](ring_measure.py) uses [translation
orbits](../d2_xy_yx_chirality_imps_20261118/scripts/ring/ring_ed.py)
and scans both parities and every momentum for the
ground. It tests that the ground line in each selected
block is simple. The inverse skips energies within
$10^{-8}$ of the minimum. We diagonalize small blocks
in full. For larger targets we deflate the first 20
levels, add their exact spectral contributions within
solver accuracy and use conjugate gradients on the
complement. The [data](stress/) with infinite velocity
cutoff include this whole complement. Other rows cover
only positive energies through $v_{\max}|q|$, included
only where the computed spectrum extends beyond that
cut or exhausts the block. These rows are excluded
from the [summary](ring_summary.py).

The [test](ring_test.py) compares ground energies,
degeneracies, both columns and the full inverse with
literal spin matrices for six modes at 7, 8 and 9
sites. At 14 sites it compares 4 and 20 deflated
levels for both fields. [Test output](ring_test.txt).
The largest inverse residual through 20 sites was
$1.42\cdot10^{-10}$ or less. Residuals and low-level
completeness are numerical diagnostics only.

Codex GPT-6, 2026-12-19. No independent review.
