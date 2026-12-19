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
`python3 fit.py` to write all five tables to one CSV file. Synthetic tests inject a complex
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

## 256 sites, even four-term sector and odd phase-1.53 sector

The even four-term state is the higher of the two recorded
energy branches at this length. Treat it separately. Using the
same estimator, the largest raw forbidden cross-block correlation
is below $2.5\,10^{-11}$. The projected ratios of second to
first singular value are below 0.00042 for $K$ and 0.00164 for
$B$. The right replacement ratios in the chirality block are
1.107–1.113 for $X'_{P_3}$ and 0.534–0.536 for $Y'_{R_2}$.

| Window at quarter anchors | P2 | P3 | Y2 | X3 | YR | X2 | Y3 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0.10–0.30 | .888 | .874 | .853 | .854 | .855 | .949 | .953 |
| 0.15–0.38 | .910 | .891 | .868 | .869 | .869 | .984 | .984 |

For each window, anchor set and estimator variant separately form
$$
 \Delta=\min(p_{X2},p_{Y3})-\max(p_{Y2},p_{X3},p_{YR}).
$$
Across the six rows the range for the primary fit is 0.0845–0.1146,
compared with $-0.0338$ to 0.0134 in the even 128-site state.
All six estimator variants give a positive difference at 256 even.
The smallest among them is 0.0626, with linear background.
This diagnostic was chosen after seeing the slopes. The raw
separation-two opposite quadrature X2 peaks near $0.79\pi$ and
the relative residuals of the opposite-block fits reach 0.063.
Thus these are separations between *fitted* staggered components.

For the phase-1.53 odd state over both pair distances and six
averages, the free frequency is $-0.997008\pi$ to $-0.996980\pi$.
The relative residual ranges are 0.1215–0.1540 for fixed $\pi$,
0.00051–0.00616 for the valley sum and 0.00029–0.00123 for the
individual free pair peaks. The latter fits give slopes from
0.6267 to 0.6326. The disagreement with a single complex phase
at fixed $\pi$ grows from the first size. The chain length and
the optimal parity both changed.

Run `python3 split.py` on [the table](fits.csv) for a
[matched summary](split.py).

## 256 sites, odd four-term sector

The lower-energy odd state at $L=256$ has the same direction of
the quadrature split as the even state. It has a smaller split.
The [raw block test](blocks.txt) gives maximum cross-block
correlation below $2\,10^{-10}$. For the two primary windows
the fixed-$\pi$ fits are

| Window at quarter anchors | P2 | P3 | Y2 | X3 | YR | X2 | Y3 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0.10–0.30 | .873 | .864 | .849 | .851 | .850 | .913 | .916 |
| 0.15–0.38 | .893 | .881 | .866 | .867 | .865 | .938 | .938 |

Over all six averages the primary chirality-block fits span
0.8489–0.8745, while X2 and Y3 give 0.9125–0.9499.
In a like-for-like comparison $\Delta$ runs from 0.0542 to
0.0728, with minimum 0.0377 over the six estimator variants.
The largest second/first singular value ratios after harmonic
projection are 0.00042 and 0.00119 for $K$ and $B$ respectively.
The right replacement ratios for X3 and YR are 1.108–1.114
and 0.534–0.536. These are very close to the even-sector ratios.
Both normal pairs have free peak at $\pi$ for every anchor set
and window. Their fitted slopes lie between the two blocks
on the primary anchors, consistent with the two components
contributing differently to the normal correlations.
[All matched ranges](split.txt).

Together the 256-site measurements support two symmetry-resolved
finite-distance profiles. Their splitting depends on parity
and is much smaller or absent at 128 sites. One possible
interpretation is a scale-dependent anisotropy of the pair
quadratures. These data cannot distinguish that explanation
from boundary effects, corrections to scaling, or finite bond
dimension. In particular, treating a single normal-pair slope
as the exponent of an undressed Gaussian field would skip the
[operator identification problem](../qubit_ir_cft_team_20261123/TODO.md).
