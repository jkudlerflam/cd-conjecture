# Testing the current projection on periodic qubits

**[Numerical.]** At $L=16,18,20$ there is a large
second eigenvalue of the mode-one inverse probe Gram
at $h=1.783$. The gap from the second to the third
eigenvalue is much smaller at $h=1.772$. The change
across modes is too large to treat the probe matrix
as constant. The [conditional two-mode formula](QUOTIENT.md)
is therefore a diagnostic at these sizes. It does
not give a reliable charge assignment.

## Choices fixed across sizes and fields

Use the [same Hamiltonian, solver and sectors](RING.md).
The four site-centred probes are exactly the ones
in [the separated-point calculation](../qubit_current_moments_20261219/ops.py).
Write $D_{jk}=(X_jY_k-Y_jX_k)/2$ and
$K_{jk}=(X_jX_k+Y_jY_k)/2$. Use $n=-Z_j/2$,
the means of the two incident $D$ and $K$ bonds
for $D_1,K_1$, and $D_{j-1,j+1}$ for $D_2$.
Each [CSV](currents/) stores the unnormalized
inverse Gram matrix in the order $B,n,D_1,K_1,D_2$
with $B$ bond-centred. Use the full inverse with
the ground block removed, and no penalty. Project
$b$ against $n$, against $n,K_1$, against $n$ with
each remaining probe, and against all four. These
are all sets containing the field with one, two or
four columns. Since the field is always included,
this amounts to using the site response divided
by $\cos^2(q/2)$ after projection. At fixed mode
this factor tends to one.

Project separately in each momentum and ground
channel, then average over signs and ground labels.
Let $S_m$ be this normalized squared residual with
factor $12/m$. Write $C_m=(m^2 S_m-S_1)/(m^2-1)$.
Here is the comparison at 20 sites.

| $h$ | $m$ | $n$ alone | $+K_1$ | $+D_1$ | $+D_2$ | All four |
|---:|---:|---:|---:|---:|---:|---:|
| 1.772 | 2 | 1.217 | 1.121 | 1.061 | 0.935 | 0.237 |
| 1.772 | 3 | 1.849 | 1.382 | 0.705 | 1.094 | 0.143 |
| 1.783 | 2 | 1.529 | 1.489 | 1.508 | 1.487 | 1.324 |
| 1.783 | 3 | 1.625 | 1.579 | 1.011 | 1.625 | 0.954 |

At 18 sites the all-four values at 1.783 are 0.480
and 0.481, so even excellent agreement of two modes
can be unstable across sizes. Redundant probes can
cause over-subtraction [even asymptotically](QUOTIENT.md#when-probes-are-redundant).

## Testing a necessary condition

The [full table](currents_summary.txt) gives the
ordered eigenvalues of $4\pi^2m\,W_m^\dagger W_m$
in (15), averaged **after** diagonalization. The
extra $4\pi^2$ is common to every mode. If the
current assumptions hold, the spectra must become
independent of the mode. Here are the second and
third eigenvalues in the specified probe basis.

| $L$ | $h$ | Mode 1 | Mode 2 | Mode 3 |
|---:|---:|---:|---:|---:|
| 18 | 1.772 | 2.61, 0.239 | 8.71, 1.39 | 10.41, 3.40 |
| 18 | 1.783 | 62.36, 0.610 | 45.63, 13.33 | 49.93, 15.79 |
| 20 | 1.772 | 1.41, 0.427 | 4.52, 1.14 | 7.84, 2.51 |
| 20 | 1.783 | 70.43, 0.467 | 95.47, 13.22 | 40.54, 13.21 |

The third eigenvalue at $L=20$, $h=1.783$ grows
by a factor above 28 from mode one to mode two.
At the same size the second eigenvalue at 1.772
changes by a factor above five from mode one to
mode three. The eigenvalues measure inverse-weighted
probe strength. Even a stable ratio would depend
on probe normalizations and velocities.

## Checks and reproduction

Use NumPy and SciPy as in [the two-source run](RING.md).
Run in this directory. The largest local measurement
took about 75 seconds on one CPU.

```sh
python3 currents_test.py
for L in 8 10 12 14 16 18 20
do
    python3 ring_currents.py "$L" --output currents
done
python3 currents_summary.py
```

The [spin test](currents_test.py) checks the five
Fourier sources for all six signed modes on eight
and nine sites at both fields. [Output](currents_test.txt).
The [measurement](ring_currents.py) uses the same
parity and translation blocks as the two-source run.
The [summary](currents_summary.py) verifies the first
two columns' Gram against that run, ground labels,
inverse residuals, the antiunitary reality condition
and positivity to numerical precision.

Codex GPT-6, 2026-12-19. No independent review.

The [22-site data](REAL.md#first-extension-to-22-sites)
use the real symmetry basis for all five columns.
