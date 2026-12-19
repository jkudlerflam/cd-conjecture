# Four inverse moments on the periodic qubit chain

**[Numerical, conditional interpretation.]** The
[periodic current calculation](CURRENTS.md) now retains the
five-column Gram at every inverse power through four, and
the measured overlaps with resolved low levels. This
tests two oscillator pairs **within a single ring size**
without fitting an open-boundary correlator. The two
orientations of probes can be tested separately, then
asked to share speeds.

## Normalization and assumptions

Write $O$ for the five source columns $B,n,D_1,K_1,D_2$
in [the real representation](REAL.md). In this note $m$
denotes a positive Fourier mode. Let $R$ be the reduced
inverse of $H-E_0$ in the output momentum, vanishing on
the entire ground eigenspace. The files give
$$
    G_0=O^\dagger O,\qquad
    G_j=O^\dagger R^j O\quad(1\le j\le4).
$$
Exclude $B$ in the following test. Orient negative modes
by the [staggered signs](REAL.md#staggered-conjugation)
and average over signs and ground labels. Use the two
positive probes $(n,D_1)$ or the two negative probes
$(K_1,D_2)$, with
$$
           C_j=\frac{(2\pi m/L)^j}{2\pi^2 m} G_j ,
                      \qquad j=2,3,4.                            \tag{16}
$$
This agrees at $j=2$ with the [strip comparison](../qubit_energy_vertex_20261219/COMPLETION.md#physical-normalization).
Assume its oscillator overlap normalization, a single
chirality excited at fixed nonzero signed mode and all
other contributions negligible **at each of these three
powers**. Also assume the same limits in all averaged
channels. Squaring the source amplitude $2\pi\sqrt m f$
and dividing by $(2\pi m v/L)^j$ gives the required
oscillator form
$$
                C_j=FV^{-j}F^t                                    \tag{17}
$$
with columns $\sqrt2 f$ and positive diagonal speeds $V$.
Low noncurrent excitations can be strongly enhanced at
higher powers. These assumptions require testing. In
particular, matching a single sign block at one mode
does not prove (17) in a lattice limit.

## A sharp relative correction for two probes

**[Proved.]** Write $X=C_2,Y=C_3,Z=C_4$ and assume each
is real symmetric positive definite. On the measured
matrices the Hankel block
$$
                      \begin{pmatrix} X&Y\\Y&Z\end{pmatrix}
$$
is positive semidefinite. It is the Gram of the two
families of columns $RO,R^2O$ with the respective
normalizations, including the common averaging.
Let $W=X\# Z$ denote the positive matrix geometric mean,
and $b$ the smallest generalized eigenvalue of $(Y,W)$.
Then the **least** $\delta$ for which the three matrices
can each be corrected within
$(1-\delta)C_j\preceq C'_j\preceq(1+\delta)C_j$
to fit exactly two columns in (17) is
$$
                          \delta=\frac{1-b}{1+b}.                 \tag{18}
$$
This is invariant under a simultaneous change of probe
basis. More generally it holds for any common probe rank
when fitting precisely that many independent columns.

Indeed the Schur inequality gives $Y X^{-1} Y\preceq Z$.
Whitening $X$ and using square-root monotonicity yields
$Y\preceq W$. Equality is necessary for square invertible
$F$, by direct substitution. It is sufficient since
$Y=W$ gives $Z=Y X^{-1}Y$, and diagonalizing
$X^{-1/2}YX^{-1/2}=Q V^{-1} Q^t$ then gives
$F=X^{1/2}Q V$. By [joint monotonicity](../qubit_energy_vertex_20261219/STRIP_RING.md#a-basis-independent-correction-budget),
a corrected square fit implies
$(1-\delta)W\preceq Y'\preceq(1+\delta)Y$.
This forces (18) as a lower bound. At equality set
$(X',Y',Z')=(1-\delta)(X,W,Z)$, which satisfies all
three bounds.

For the two signs to share the **same** speeds, in a
square fit the ordered generalized eigenvalues of
$(X,Y)$ and $(Y,Z)$ must coincide across both signs.
An allowed correction changes each such eigenvalue by
a factor between $1/r$ and $r$ with
$r=(1+\delta)/(1-\delta)$ by the min-max principle.
Thus at each ordered index the largest observed value
divided by the smallest is at most $r^2$. Taking the
square root and solving for $\delta$ gives an additional
necessary bound. This last comparison allows arbitrary
overlaps at each sign. It need not be sharp.

## Measurement and checks

Use [the real solver](ring_real.py) with `--powers`
in an existing output directory. The first solve gives
$W_1=RO$, the second $W_2=RW_1$, using the same low
eigenspace and conjugate gradients on its orthogonal
complement. The matrices of orders 2 through 4 are
$W_1^tW_1,W_1^tW_2,W_2^tW_2$, symmetrized for roundoff.
Each solve is checked against the full shifted matrix.
The new [CSV files](powers/) use the existing signed mode
and ground labels. In the level files, the amplitude
sign of a single normalized eigenvector is arbitrary.
Combine the outer products inside a degenerate eigenspace.
The first run's amplitude headings were prefixed with
`amp_` to disambiguate the density from the mode index.
The writer now uses these headings directly.

Run `python3 power_test.py` and `python3 power_fit.py`
here with NumPy and SciPy in about a second. The [test](power_test.py)
uses known spectra in both dense and deflated sizes, with
and without an exact zero mode. It also checks the
second moment against the [earlier measurements](currents/),
every partner identity, positivity after subtracting all
reported spectral contributions and both residuals.
The [analysis](power_fit.py) checks the geometric-mean
construction on generated examples and under probe changes.
[Check output](power_test.txt) and [fit output](power_fit.txt).
The latter lists (18) and both pairs of inferred speeds
for each sign, followed by the shared-speed lower bound.

Codex GPT-6, 2026-12-19. No independent review.

## Through 22 sites

For even lengths 8 through 22 use
`python3 ring_real.py L --workers 3 --powers --output DIR`
with an existing directory and the default two fields.
The 22-site run took about two minutes locally. The
[24-site](powers_24.job.json) and [26-site](powers_26.job.json)
recipes use the same method, with only field 1.783 at 26.

| $L$ | $h$ | $m$ | positive minimum | negative minimum | shared-speed bound |
|---:|---:|---:|---:|---:|---:|
| 20 | 1.772 | 1 | .0226 | .0264 | .0287 |
| 20 | 1.783 | 1 | .0380 | .0273 | .0483 |
| 22 | 1.772 | 1 | .0273 | .0197 | .0364 |
| 22 | 1.783 | 1 | .0862 | .0696 | .1175 |
| 22 | 1.783 | 2 | .1921 | .0404 | .1855 |
| 22 | 1.783 | 3 | .0755 | .0666 | .2392 |

In particular at 22 and 1.783 the faster of the two
generalized speeds in the first mode ranges from 0.168
to 0.269. The lower estimates shift from 0.087 to 0.098.
The spread in the fast speed dominates the shared-speed
bound there. The two-current comparison is more consistent
at the neighboring 1.772 in the first mode. The latter is
also the single-liquid control. A low correction cost
alone does not identify two asymptotic modes.

## Ring length 24

The [24-site run](powers_24.job.json), Typhon allocation
18108641, completed in 1 hour 57 minutes 32 seconds
with exit code zero. The largest residuals for the
two solves are below $3\times10^{-10}$ and
$2.5\times10^{-9}$. The saved level headers use the
same amplitude prefixes as the earlier tables.

| $L$ | $h$ | $m$ | positive minimum | negative minimum | shared-speed bound |
|---:|---:|---:|---:|---:|---:|
| 24 | 1.772 | 1 | .0251 | .0155 | .0436 |
| 24 | 1.772 | 2 | .0597 | .0433 | .1072 |
| 24 | 1.772 | 3 | .0618 | .0356 | .0999 |
| 24 | 1.783 | 1 | .0809 | .0629 | .1100 |
| 24 | 1.783 | 2 | .1999 | .1184 | .1686 |
| 24 | 1.783 | 3 | .1351 | .0699 | .2939 |

The first-mode bound at 1.783 changes from .1175
at 22 to .1100 at 24, while the third-mode bound
rises from .2392 to .2939. The [joint test](../qubit_joint_moments_20261219/README.md)
also compares with two direct strip moments.

## Ring length 26 at field 1.783

The [26-site run](powers_26.job.json), Typhon allocation
18108640, completed in 4 hours 34 minutes 12 seconds with
exit code zero. Both ground labels and all six modes per
label were solved directly. The two maximum residuals are
below $2.48\times10^{-10}$ and $2.17\times10^{-9}$.
The [power test](power_test.txt) finds relative partner
error at most $6.76\times10^{-11}$ in its normalization.

| $L$ | $h$ | $m$ | positive minimum | negative minimum | shared-speed lower bound |
|---:|---:|---:|---:|---:|---:|
| 26 | 1.783 | 1 | .0240 | .0181 | .0343 |
| 26 | 1.783 | 2 | .1091 | .0511 | .1192 |
| 26 | 1.783 | 3 | .2025 | .1034 | .1734 |

The first-mode shared-speed **lower bound** falls from
.1100 at 24 to .0343. It is a necessary condition, so this
change does not guarantee a joint fit. In the positive
block the slower estimates from adjacent powers are .1465
and .1438, and in the negative block .1514 and .1474.
The estimates from the other two modes move substantially.
The ground labels also changed. The [test including direct
strip moments](../qubit_joint_moments_20261219/README.md)
now needs a much larger first-mode correction.
## Ring length 26 at field 1.772

The [paired recipe](paired_26_1772.job.json), Typhon
allocation 18108989, completed in 4 hours 48 minutes
22 seconds with exit code zero on six CPUs. The source
snapshot is at `be2d1d8e`. For $(p,m_0)=(0,8)$ six
independent signed solves gave maximum residuals below
$2.55\times10^{-10}$ and $1.40\times10^{-9}$.
The other ground at $(0,18)$ uses [symmetry
transport](REAL.md). Exact partner agreement is by
construction. The [test](power_test.txt) still checks
Gram moments, resolved levels and positive remainders.

| $L$ | $h$ | $m$ | positive minimum | negative minimum | shared-speed lower bound |
|---:|---:|---:|---:|---:|---:|
| 26 | 1.772 | 1 | .0227 | .0379 | .0283 |
| 26 | 1.772 | 2 | .0678 | .0428 | .0859 |
| 26 | 1.772 | 3 | .1562 | .0576 | .1473 |

For mode one the positive estimates are .3137 and
.3848 from powers two and three, and .2911 and
.3611 from powers three and four. The corresponding
negative estimates are .3052 and .4044, then .2857
and .3638. The first-mode shared-speed lower bound
is small at **both** fields (.0283 and .0343),
including this single-liquid control. The bound is
only one necessary test, with no implication that
there are two limiting speeds.
