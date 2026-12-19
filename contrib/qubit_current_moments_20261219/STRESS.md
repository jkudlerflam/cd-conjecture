# A separate test using the physical energy current

**[Proved, conditional]** The open-chain stress correlations give two
different moments of the speeds, even in a nonvacuum sector. This
calculation makes no use of the transport fit of the four probes.
It requires more assumptions about the boundary. It is a test of a
stress-tensor identification for the [four-term chain](README.md).

## Local convention and possible improvements

Use bonds $h_i$ including half fields and the energy flux
$j_i=i[h_{i-1},h_i]$. In the interior the continuity equation is
$\dot h_i=j_i-j_{i+1}$, by the disjoint supports of all other
bonds. Thus for $e_i=(h_{i-1}+h_i)/2$,
$\dot e_i=(j_{i-1}-j_{i+1})/2$. In particular the measured flux
has a fixed normalization. Adding a spatial difference to the
energy density can still change the flux by a time derivative.

For the four-term model the [antiunitary reflection](../qubit_ir_cft_team_20261123/theory/THEORY.md)
$\Theta$ sends both $e_i$ and $j_i$ to their counterparts at $-i$
in a site-centred coordinate. The reversal of bond order and the
conjugation of $i=\sqrt{-1}$ cancel for the flux. Each of
$n,D_1,K_1,D_2$ has the same reflection sign $+$. Indeed, in the
uniform pairing frame $X$ is real, $Y$ is imaginary, so the minus
on a chirality is cancelled by reversal. The hopping sum and
density are unchanged. Consequently no real linear combination
of first spatial derivatives of these four smooth fields can
improve the density in a reflection-equivariant identification.
The same exclusion holds for their first time derivatives in
the flux. This is a limited exclusion. Other fields, a different
boundary state, and residual oscillations must be checked separately.

## Exact strip calculation under the stress hypothesis

Assume independent sectors indexed by $a$, each with positive
speed $v_a$ and Virasoro charge $c_a$. Take a common strip width
$R$, positions $0<x<y<R$, and $k=\pi/R$. Assume each sector
reflects into itself, with the following folded stress expansion,
in a normalized product of highest weight states of weights $h_a$:
$$
 T_a(x)=k^2\left(\sum_{m\in\mathbb Z}L_{a,m}e^{imkx}-c_a/24\right),
 \quad
 e(x)=\sum_a\frac{v_a}{2\pi}(T_a(x)+T_a(-x)),\quad
 j(x)=\sum_a\frac{v_a^2}{2\pi}(T_a(x)-T_a(-x)).
$$
Either simultaneous sign convention for the flux gives the same
autocorrelation. These are assumptions on the measured, smooth
stress operators up to constants. For a lattice scaling limit
require an $o(R^{-4})$ error in each filtered separated connected
correlation at fixed macroscopic positions away from coincidence
and the ends, including filter tails and all other operator terms.

Suppressing the sector index, the only connected matrix elements
of the Virasoro modes are
$$
 \langle L_m L_{-m}\rangle_c
  = 2m h+\tfrac{c}{12}(m^3-m),\qquad m>0,
$$
by the highest weight condition, $L_0$ grading, and the commutator.
The zero mode has no variance. For $z$ inside the unit disk,
$\sum m z^m=z/(1-z)^2$ and
$\sum(m^3-m)z^m=6z^2/(1-z)^4$, by differentiating a geometric
sum over positive $m$. Their radial limits at $z=e^{-iku}$ away
from $u=0\bmod 2R$ give
$$
 \langle T(x)T(x+u)\rangle_c
 =\tfrac{c}{2}K_4(u)-2hk^2K_2(u),\qquad
 K_p(u)=\left[\frac{k}{2\sin(ku/2)}\right]^p .
$$
Set $K_p^\pm=K_p(y-x)\pm K_p(y+x)$,
$A_b=\sum_a c_a v_a^b$, $B_b=\sum_a h_a v_a^b$.
The two equal-time tests are therefore
$$
 4\pi^2 C_{ee}=A_2 K_4^+-4k^2 B_2 K_2^+,\qquad
 4\pi^2 C_{jj}=A_4 K_4^--4k^2 B_4 K_2^- .
$$
Both signs of the image and both nonvacuum terms matter at fixed
fractions of the strip. In the interior limit $1\ll y-x\ll R$
the leading coefficients of the inverse fourth powers are
$A_2,A_4$ in these units, provided the assumed errors are small
there too. In particular in that limit a common speed predicts
$A_4/A_2=v^2$.

A positive sum of sectors satisfies
$\sum c_a\ge A_2^2/A_4$ by Cauchy–Schwarz, with equality only
at a common speed. If there are two unit-charge sectors, the
squared speeds must be
$$
            \frac{A_2\pm\sqrt{2A_4-A_2^2}}2 .
$$
A negative discriminant or a nonpositive smaller root fails that
test. A slow second sector is hard to resolve because its
contributions start quadratically and quartically in its speed.
A fit to finite-chain data without control of errors cannot be
used as a lower bound on the microscopic central charge.

## Two spatial averages

A one-sided filter leaves a large oscillatory dependence on the
first position in the [pilot state](PILOT.md). Instead preaverage
the left insertion and retain the full allowed right coordinate.
The [transfer scan](smoothed.py) accumulates weighted left
environments at the cut after each five-site insertion. It advances
one environment per filter and observable. Only right insertions
disjoint from every left support are used. Subtract the product
of filtered left and right means. Use the same linear averages on
the kernels, with $x=i+1/2$, $y=j+1/2$, $R=L$ as a finite-size
convention. A bounded position or width correction changes the
macroscopic limit by relative order $1/L$ for each kernel away
from zeros. The actual accuracy of that convention is unknown.

**[Numerical]** Run `python3 test_smooth.py` with NumPy and
SciPy, about a second. Comparison to individual unfiltered
contractions on random 28-site states of each parity, including
overlapping and signed filters, gives maximum absolute error
$8.14\,10^{-16}$. The [128-site job](four128s.job.json) uses left
centres $L/4,3L/8$ with six convolutions of widths 4, 5 and 7.
The two 256-site recipes use widths 5, 7 and 11. Scripts and
derivation by Codex (GPT-6), 2026-12-19. No independent review.

## Analysis grid fixed before retrieving the two-sided scans

[The analysis](smoothfit.py) uses the same box width on the two
sides and centres the right filter at $x+r$ when the left centre
is $x$. For 128 sites take $r=28,32,\ldots,56$ and for 256 sites
$r=32,40,\ldots,112$. Require $r\ge6(w-1)+8$ to include all
seven right derivative positions with disjoint supports. Filter
the inverse-power moments with **both** windows as well. Report
separate Q and T positions (quarter and three eighths). The
columns give the smallest eigenvalue of $M_0$, smallest and
largest absolute velocities from $B,\sqrt Q,T,\sqrt S$, and
$4\pi^2 C_{ee}/K_4^+$ and $4\pi^2 C_{jj}/K_4^-$ after filtering.
An invalid metric suppresses the $B,Q$ estimates. A nonreal
spectrum (imaginary part above $10^{-6}$) suppresses its minimum.
The A row uses the [stacked fit](PILOT.md) with the two filtered
left positions and the same columns from slow through pairing
error as in that pilot.

For each width regress each of the last two normalized stress
columns on the constant and the corresponding ratio of filtered
$-4k^2K_2^\pm$ to filtered $K_4^\pm$. Use unweighted least
squares on the ratios, reporting $A,B$ and the residual norm
relative to the normalized observations. Check each left position
separately, both together and both restricted to the farthest
half of separations (round the number retained up). No positivity
constraint. Consistency of signs, magnitudes and position
dependence should be checked before any velocity interpretation.

**[Numerical, synthetic test.]** Run `python3 test_fit.py` here,
NumPy only, under one second. The [test](test_fit.py) builds
line correlations with signed speeds $\pm0.07,\pm0.31$ and
an independent doubled-strip stress sum with unit charges and
weights $0.2,0.03$. Both lengths recover the stress regression
to absolute error below $5\cdot10^{-16}$. The worst relative
stencil error in $T,S$ on the synthetic grid is below
$1.7\cdot10^{-6}$. These are implementation checks, with no
estimate of the physical scaling corrections. Use
`python3 smoothfit.py smooth/FILE.npz` to run the measurements
alongside the matching unsmoothed file in `data`. Both files
must have matching tensor and record hashes.

The [joint error analysis](REGION.md) computes the correction
thresholds needed for a lower bound above one, and separately
for a single-speed model of charge one.
