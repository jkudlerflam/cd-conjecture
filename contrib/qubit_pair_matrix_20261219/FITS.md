# Separating the finite-window staggered signal

**[Numerical]** With the [measurement protocol](README.md),
the dominant *normal* pair carrier and the largest carrier in
every individual Hermitian quadrature need not coincide. For
example at 128 sites in the four-term model, on the four-anchor
quarter-chain average in the first window, the unfiltered Fourier
maxima are at $\pi$ for both normal pairs, $Y'_{P_2}$, $X'_{P_3}$,
$Y'_{R_2}$ and $Y'_{P_3}$. The $X'_{P_2}$ diagonal instead peaks
near $\pm0.788\pi$, close to the one-body valley difference
$0.792\pi$. The chirality block and its opposite block can both
carry a staggered term despite this difference.

## Fit specification

For each of the six [anchor and window choices](README.md#compact-measured-data-and-first-cross-check),
average connected rows at fixed separation $r=j-i$.
Use the [free Fourier estimator](FREQUENCIES.md) separately on
each one-body row average, giving $q_a<q_b$ in units of $\pi$.
Write $g=q_b-q_a$. Use the open-chain shape of the
[historical estimator](../../codex/work_C193/ckpt_meas/ana193.py)
times an $r$-independent scale,
$$
 F_i(r)=\frac{2(L+1)}{\pi}
 \frac{f(r)f(2x_i+r)}{\sqrt{f(2x_i)f(2x_i+2r)}},\qquad
 f(u)=\sin\frac{\pi u}{2(L+1)},\quad x_i=i+1+d/2 .
$$
Here $d$ is the span of the diagonal probe. Fit the *unfiltered*
row average $y(r)$ directly by least squares in the form
$$
 r y(r) = A r e^{i\pi q r}\operatorname{mean}_i F_i(r)^{-p}
       + \sum_{h\in\{0,\pm g,\pm(1-g)\}}
                e^{i\pi h r} \sum_{j=0}^{m} c_{hj} \mathcal P_j(u_r)
       + \varepsilon(r).
$$
The Legendre polynomials use the affine coordinate $u_r$ mapping
the window to $[-1,1]$. The choice of $g,1-g$ allows for valley
differences and the two nearly opposite same-valley pair
harmonics. The latter are exactly opposite modulo two for an
exact valley sum of $-1$. Approximating them this way for the
other model is one source of uncertainty. This choice of
background was motivated by the observed spectra. These are
descriptive fits, with no statistical significance test.

Project out the constant-frequency and sine/cosine background
columns by QR. Fit $A$ by linear projection at each $p$ and
minimize the squared residual for $-1\le p\le4$. The coefficient
is complex for the normal rows, real for the staggered Hermitian
diagonals. The primary fit has $q=-1$ and $m=2$. This uses 15
linear background columns on 26 to 59 data points, so residuals
can be small partly through the freedom in the model. The
reported residual is its Euclidean norm divided by the norm of
the projected, $r$-weighted data. Retention is the fraction of
the fitted signal's norm left by the same projection. No log
absolute value or nonlinear phase unwrapping is applied.

In the [table](fits.csv), columns p, rms, real, imag, retention
refer to the primary fit. For the complex normal rows P2 and
P3, pfree and psum with their residuals use respectively the
free peak of that pair row and the sum of the two one-body peaks.
The column qfree lists the raw Fourier maximum even for the
Hermitian probes. The latter are only fitted at $\pi$. Columns
p1 and p3 change $m$ to 1 and 3, omitting cubic backgrounds of
condition number at least 1000. Line uses $F=r$, while low and
high shift $g$ by $\mp0.002$. The last eight columns repeat
the [block diagnostics](README.md#compact-measured-data-and-first-cross-check)
using the linear coefficient of $(-1)^r/r$ from the same
quadratic projection on every entry. Block labels have physical
symmetry significance only for the four-term chain. YR refers
to $Y'_{R_2}=-\kappa_2/2$.

## First size

For the 128-site even state of the four-term chain, the slopes
at fixed $\pi$ on the four quarter-chain anchors are

| Window | P2 | P3 | Y2 | X3 | YR | X2 | Y3 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0.10–0.30 | .817 | .811 | .811 | .813 | .829 | .825 | .805 |
| 0.15–0.38 | .875 | .862 | .856 | .856 | .871 | .904 | .885 |

In particular both pairs in the chirality block track the
chirality slope to within 0.02 on these two windows. Across all
three anchor sets their three primary slopes span 0.802 to 0.889.
Replacing the shape by $r$ raises the largest of the three above
one on the later window at the eighth and three-eighths anchors.
The harmonic projection reduces the maximum second/first
singular value ratio of the opposite block from 0.0313 to below
0.0026 over the six averages. The two blocks' slopes overlap.
This supplies no firm ordering of scaling dimensions.

For phase 1.53 at the same length the two normal-pair free
slopes on the primary anchors lie between 0.611 and 0.625.
In the second window the residual of the complex fit drops from
about 0.071 at fixed $\pi$ to 0.009 at the one-body sum,
then below 0.002 using the individual pair peaks.
A small fitted phase drift is measurable on these states even
though the shift is below the Fourier bin width. It does not
establish an incommensurate limit.

## Reproduction and interpretation

Codex (GPT-6), 2026-12-19. [Python script](fit.py), Python
3.10+, NumPy and SciPy, a few seconds locally. In this folder run
`python3 fit.py four_L128_P0_rand7000 p153c_L128_P0_rand1540`
to write the first-size table. Synthetic tests inject a complex
or real power with the open-chain shape and large backgrounds
of the specified form. The recovered amplitudes and slopes
agree within $10^{-7}$. This checks implementation only.

The chord shape, common amplitude across adjacent anchors,
background frequencies and slow envelope are hypotheses.
Changing the window probes boundary and other finite-size
effects. The data at one bond dimension per size have no
extrapolation to zero truncation. None of these fitted parameters
alone identifies a scaling dimension, a charge-four locking
operator, or a Virasoro central charge.
