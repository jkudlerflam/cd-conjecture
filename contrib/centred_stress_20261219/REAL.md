# A real basis for every momentum block

**[Proved.]** For the [four-term qubit ring](RING.md)
the two energy columns and [four current probes](CURRENTS.md)
admit a common real representation at **each** momentum.
An additional antiunitary relates different momenta on
even rings. Together these reduce the cost of the full
sector search and give exact checks on inverse moments.

## Reflection and complex conjugation

Use bit one for down spin, $T:j\mapsto j+1$, reflection
$P:j\mapsto-j$, conjugation $K$ in the bit basis and
$U=\bigotimes_j\operatorname{diag}(1,i)$. Set
$\Theta=PUK$. The one-site action of $UK$ exchanges $X,Y$
and fixes $Z$. Reflection reverses the orientation of
each $XY,YX$ contribution, undoing that exchange, and
negates its centre, undoing conjugation of the Fourier
phase. The same holds for the oriented differences
$D_{jk}$, the symmetric $K_{jk}$ and every diagonal term
at its own centre. The incident-bond averages supply only
a real cosine factor. Thus $\Theta$ fixes the Hamiltonian
and each signed mode of each column. Since
$\Theta T\Theta^{-1}=T^{-1}$ and $\Theta$ is antilinear,
it preserves the translation eigenvalue.

In the [orbit convention](../d2_xy_yx_chirality_imps_20261118/scripts/ring/ring_ed.py)
let $x_i$ have period $p_i$ and $N_i$ down spins. In the
block with $k=2\pi m/L$ include $i$ if $e^{ikp_i}=1$, with
$$
 |i;m\rangle=p_i^{-1/2}\sum_{s=0}^{p_i-1}
                       e^{-iks}T^s |x_i\rangle .
$$
If $Px_i=T^a x_j$, changing summation variable to
$a-s$ gives $\Theta |i;m\rangle=d_i |j;m\rangle$
with $d_i=i^{N_i}e^{ika}$. Here the $i$ in the power
denotes the imaginary unit. Since $\Theta^2=1$,
the partner phase is the same. For fixed orbits take
$\sqrt{d_i}|i;m\rangle$. For a pair use the columns
$$
 \sqrt{d_i/2}\,(|i;m\rangle+|j;m\rangle),\qquad
 i\sqrt{d_i/2}\,(|i;m\rangle-|j;m\rangle)
$$
with one choice of square root. These orthonormal
vectors are fixed by $\Theta$. Consequently all the
stated rectangular maps between such bases are real,
as are inverse responses with a real ground vector.
The calculation checks the discarded imaginary parts
before any real solve. It requires a simple minimum
within each minimizing block.

## Staggered conjugation

For even $L$, $\Xi=(\prod_{j\ {\rm odd}}Z_j)K$ fixes
$H$ too. The two-spin terms containing one $Y$ pick up
two minus signs. Translating the odd sublattice exchanges
it with its complement, so
$T\Xi T^{-1}=(\prod_j Z_j)\Xi$. In parity $(-1)^p$
this sends $m$ to $\bar m=pL/2-m\bmod L$. This identity
halves the search up to fixed points. Solve again in
**every** minimizing block for the response.

For $B,n,D_1,K_1,D_2$ in this order the Fourier columns
transform to the opposite modes with signs
$S=\operatorname{diag}(1,1,1,-1,-1)$. In particular
the sign of $D_2$ comes from the single $Y$ while the
two endpoints have the same sublattice. For a simple
ground in its block the phases of the two ground
vectors cancel out of the Gram matrices. Hence
$$
 G_{p,\bar m}(-n)=S\,\overline{G_{p,m}(n)}\, S .
$$
This gives another check and forces the sign- and
ground-averaged Gram matrix to have two real blocks.
The identity does not interchange projecting and averaging.

## Implementation

**[Numerical.]** The [real solver](ring_real.py)
reuses the orbit and Fourier source constructions from
the complex run. It diagonalizes or deflates the lowest
part of each target and solves all five columns by real
conjugate gradients on the complement when necessary.
Residuals use the full target Hamiltonian. The stress
cutoffs and norms are as in the [original run](RING.md).
Ground blocks, signed modes and both fields are retained
in separate rows.

Run `python3 real_test.py` here with NumPy and SciPy
or supply `--files DIR` containing fresh real outputs
for all even lengths 8 through 20. The [test](real_test.py)
checks unitarity, the full block intertwiner and both
partner spectra in every block at 8, 10 and 12, and
compares ground labels, energies, available windows,
counts and all responses with the complex calculation
through 20 at both fields. Tolerances for response
comparisons are $10^{-7}$ absolute and relative.
See [output](real_test.txt). The comparison omits the
edge of the deflation space and checks inverse residuals
separately. An example for six workers is the
[24-site recipe](real_24.job.json).

Codex GPT-6, 2026-12-19. No independent review.

## First extension to 22 sites

**[Numerical.]** Run `python3 ring_real.py 22 --workers 3 --output DIR`
with an existing output directory. The local calculation
took 109 seconds. The [stress rows](stress/) and
[current rows](currents/) come from the same inverses.
Place the corresponding CSVs there and rerun
`python3 ring_summary.py` and `python3 currents_summary.py`.
The largest absolute residual over the 18 signed solves
is below $1.35\,10^{-10}$. The [partner checks](real_test.py)
pass. The even parity ground at 1.783 has $m=0$ and
energy $-22.8358155922$. The odd parity grounds at 1.772
have $m=1,10$ and energy $-22.7743904957$.

The [full response table](ring_summary.txt) and the
[four-probe summary](currents_summary.txt) give the
following two-mode diagnostics with the definitions
of [the 20-site comparison](CURRENTS.md).

| $h$ | $m$ | $n$ alone | $+K_1$ | $+D_1$ | $+D_2$ | All four |
|---:|---:|---:|---:|---:|---:|---:|
| 1.772 | 2 | 1.313 | 1.318 | 0.993 | 0.986 | 0.427 |
| 1.772 | 3 | 1.667 | 1.686 | 1.029 | 1.370 | 0.359 |
| 1.783 | 2 | 1.534 | 1.689 | 1.448 | 1.426 | 0.704 |
| 1.783 | 3 | 2.399 | 2.448 | 1.600 | 2.252 | 0.546 |

The first mode's second and third probe eigenvalues are
7.35 and 0.580 at 1.772, and 42.42 and 8.44 at 1.783.
In the latter case the second-to-third ratio drops from
about 50 at 20 to about 5 at 22. The field-only $m=2$
diagnostic at that field is close to the value at 20
(1.529), while $m=3$ rises from 1.625 to 2.399. This
sensitivity precludes extracting a charge here.

## Extension to 24 sites

**[Numerical.]** The [24-site recipe](real_24.job.json)
ran on IAS Typhon as allocation 18108533 in 47 minutes
41 seconds using six CPUs and a 30 GB request. It completed
with exit code zero. Use `python3 ring_real.py 24 --workers 6 --output DIR`
and the same summary commands as above. Both minima have
even parity. At 1.772 the minimum has $m=12$ and energy
$-24.8391366546$, and at 1.783 it has $m=0$ and energy
$-24.9033624170$. The [partner test](real_test.py) passes
on all four probes and the energy column. The largest
full inverse residual over all 12 signed solves is below
$2.94\cdot10^{-10}$.

| $h$ | $m$ | $n$ alone | $+K_1$ | $+D_1$ | $+D_2$ | All four |
|---:|---:|---:|---:|---:|---:|---:|
| 1.772 | 2 | 1.151 | 1.339 | 0.855 | 0.940 | 0.474 |
| 1.772 | 3 | 1.512 | 1.665 | 1.024 | 1.257 | 0.424 |
| 1.783 | 2 | 1.853 | 2.241 | 1.944 | 1.756 | 1.459 |
| 1.783 | 3 | 2.698 | 2.832 | 2.063 | 2.400 | 1.676 |

At 1.783 the first-mode second and third probe eigenvalues
are 53.26 and 12.90. The all-four diagnostics at modes two
and three rise from 0.704 and 0.546 at 22 to 1.459 and
1.676 at 24. Even in the same ground labels the change
is large. The [comparison to open systems](../qubit_energy_vertex_20261219/STRIP_RING.md#ring-length-24)
also has strong mode dependence.

The separate complex [22-site stress recipe](ring_22.job.json)
completed as allocation 18108450 in 1 hour 24 minutes
51 seconds, exit code zero. Use `test_data(Path(DIR),22,('stress',))`
from the test with that complex output. Both fields,
all available spectral windows, labels, counts and stress
entries agree at the same tolerances as above.

The [higher moments](POWERS.md) extend this solver to
fourth inverse powers and retain the low-level overlaps.

The complex [22-site currents recipe](currents_22.job.json)
completed separately as allocation 18108479 in 1 hour
30 minutes 52 seconds, exit code zero. Its largest inverse
residual is below $1.25\cdot 10^{-10}$. Combine the two
complex outputs at 22 in one directory and run
`test_data(Path(DIR),22)`. Both fields pass the partner,
Gram matrix, energy and channel tests against the real
solver, with absolute and relative tolerances $10^{-7}$.

The separate [24-site higher-power job](powers_24.job.json)
also saved stress and current tables. On the fetched output
both fields pass `test_data(Path(DIR),24)` against the
earlier real solve, including signs, channels and energies.
The [higher moments](POWERS.md#ring-length-24) include the
second solve and its residuals.

The independent [complex stress calculation at 24](ring_24.job.json)
completed on Typhon as allocation 18108468 in 4 hours 30 minutes
9 seconds on one CPU, exit code zero. From this directory run
`test_data(Path(DIR),24,('stress',))` after importing from
`real_test`, with `DIR` the fetched results directory. All
16 rows agree with the real calculation at absolute and relative
tolerances $10^{-7}$ on the compared columns. These include both
fields, signed modes, energies, window counts and complex Gram
entries. As above, the test omits the extra spectral edge and
checks the inverse residual separately. The largest residual is
below $3.90\cdot10^{-11}$ at 1.772 and $1.02\cdot10^{-10}$ at 1.783.

## One solve per staggered pair

**[Proved symmetry, numerical tests.]** The optional
`--paired` switch in the [solver](ring_real.py) computes
one channel per pair $(p,m,n),(p,\bar m,-n)$ and writes
both. Nonzero $n$ means no channel is fixed, even when
the ground label itself is fixed. Use all six signed
modes on the smaller of two distinct labels, or the
three positive modes on a fixed label. Keep the original
sector scan. The default continues to solve both sides
and can check the relation independently.

The staggered transformation above commutes with taking
a reduced inverse and any real spectral window function
of $H-E_0$. This includes removing all zero modes.
So the same sign conjugation works on [every inverse
moment](POWERS.md), while the two stress columns both
have sign one. The real convention for individual level
overlaps also works. In parity $(-1)^p$ we have
$\Theta\Xi=(-1)^p\Xi\Theta$ by $U^2=\prod_j Z_j$
and reflection preserving the odd sublattice. Therefore
$i^p\Xi$ carries a $\Theta$-fixed eigenbasis to another
one. Choose the transported ground and target bases.
The level amplitudes pick up the five column signs and
the norms of both inverse residuals are preserved.

Log rows marked `transport` carry the computed partner's
residual and eigenvalue ordering. They supply no
independent convergence or symmetry check. With
degenerate target levels compare sums of outer products
over each multiplet, with complete windows at the edge.

Run `python3 paired_test.py --through 16` with NumPy
and SciPy, around ten seconds. The [test](paired_test.py)
compares both fields against the stored separate solves,
including spectra, grouped amplitude products, all five
powers, both stress columns and all currents. It includes
both fixed and exchanged ground labels and a separate run
without higher powers. [Output](paired_test.txt).
The [26-site recipe at 1.772](paired_26_1772.job.json)
uses this option. Codex GPT-6, 2026-12-19. No independent review.

## Ring length 26, field 1.783

The [full result](POWERS.md#ring-length-26-at-field-1783)
uses both real ground sectors $(p,m_0)=(1,6),(1,7)$ at
energy $-26.97939307500222$ within numerical resolution.
No transported rows were used. The 12 signed channels give
[running stress estimates](ring_summary.txt) 1.48344 and
1.66292 after projecting on the density. With
[all four probes](currents_summary.txt) these become
0.65516 and 0.55058. These are finite-size diagnostics
of the projection choice. They do not measure a central
charge independently.

Run `python3 ring_summary.py` and
`python3 currents_summary.py` here after installing the
[fetched stress](stress/stress_26_1783.csv) and
[current tables](currents/currents_26_1783.csv).
The stress aggregation accepts fields arriving separately
and checks all six signed modes on **each** ground label.
The [power test](power_test.py) also checks both partner
orientations, positive remainders after subtracting the
resolved levels and agreement with the current Gram at
power two. Only compact output tables are included.
## Ring length 26, field 1.772

The [paired result](POWERS.md#ring-length-26-at-field-1772)
at energy $-26.907044022815654$ has even ground labels
8 and 18. Six channels at 8 were solved and the six
at 18 were transported. The density-only projected
stress estimates at modes 2 and 3 are 1.10145 and
1.31490. With all four probes they are 0.24810 and
0.17971. As at 1.783 the projection choice still
matters substantially at this size.

The same commands above read the [stress
table](stress/stress_26_1772.csv) and [current
table](currents/currents_26_1772.csv). The higher
[powers](powers/powers_26_1772.csv) and [level
amplitudes](powers/levels_26_1772.csv) are included
for reproduction. Codex GPT-6, 2026-12-19. Numerical,
no independent review.
