# Physical thermodynamics and finite spectra on four states

**[Proved, simultaneous limits.]** Fix any [certified
example](README.md), including [two
bits](../d4_domain_reader_20261219/ASYMMETRIC.md).
Use the notation $A,\rho,b,X$ of the
[full-space comparison](BLOCKS.md), and set
$$
              \Delta=\lambda^2,\qquad \eta=\rho/\Delta .
$$
These estimates are uniform for sufficiently small
$\lambda>0$ and sufficiently large $U$, at the chosen member.
For the moving windows take $\lambda\to0$, $\eta\to0$.
For example $U\ge\lambda^{-5}$ gives $\eta=O(\lambda)$.
All limits concern the original nearest-neighbour physical
interaction, including all wall sectors.

## Thermal comparison

Write $f(T)$ for physical free energy per $b$ sites in
the thermodynamic limit, $f_X(u)$ for the spin reference
per cell. For $0\le T\le c$,
$$
             f(T)=A+\Delta f_X(T/\Delta)
                         +O(\rho+T e^{-c'/T}).                   \tag{7}
$$
In particular with $u=T/\Delta$ and
$\sqrt{\eta}\ll u\ll1$ (both ratios tending to zero),
$$
 f(0)-f(T)=(D_*+o(1))T^2/\Delta,\qquad
 -f'(T)=(2D_*+o(1))T/\Delta,\quad
 D_*=\frac{\pi}{24}\sum_{r=1}^{2n}\frac1{|v_r|}.                 \tag{8}
$$
Use one-sided derivatives if needed. Here $v_r$ are
slopes in cell momentum of the **excitation** matrix
$$
 h(k)=2i\,\operatorname{diag}\left(
 e^{ik}T_0-e^{-ik}T_0^t,\,J_\beta\right),\qquad
 T_0=-2\det(D_{\rm joint})B .
$$
$D_{\rm joint}$ is the coefficient matrix in the
[joint response](../d4_domain_reader_20261219/JUNCTION.md#joint-response),
$B$ the asymmetric transfer, and $J_\beta$ the skew
path with upper entries $1-p_i$ of (17). The
[Jordan–Wigner convention](../small_marker_order_20261219/PACKET.md#exact-spin-projection)
uses all alpha modes then all beta modes in a cell.
The closing twist is minus total spin parity. In
particular $i\gamma_{a,i}\gamma_{a+1,j}$ with global
alpha Majoranas gives
$(\alpha_i P_b)_a(i\alpha_j)_{a+1}$ before the seam.
The beta modes are gapped. The $2n$ signed zeros are
simple by the respective determinant certificates.
Definiteness of the symmetric part of $B$ is unnecessary.

For the proof take $L=bJ$ and let $Z_X$ be the periodic
spin trace at temperature $u$. On the lower comparison
in (3) measure good cells and uncovered letters.
For $m=m_*>0$ the number of blocks is at most
$\binom Lm 4^m$. Once the uncovered set is given, every
covered run must tile uniquely from its left edge, with
only the suffix bits unrecorded. The $m=0$ case has $b$
origins. In a defective block join all retained cells in
order, inserting $m/b$ free spin cells at one cut. The
additional terms for comparison to the full periodic
chain have norm at most $C m$, by the bounded strength
per spin cell and at most $m$ run boundaries. Adding the
free spins can only increase the trace and leaves the
minimum unchanged. The extra $C\Delta m$ costs less than
half the defect gain at small $\lambda$. Thus by
eigenvalue monotonicity on (3) and interlacing on the
sum of perfect origins,
$$
 b Z_X e^{-(JA+C\rho L)/T}
 \le Z_{\rm phys}
 \le Z_X e^{-(JA-C\rho L)/T}
                    \left[b+(1+4e^{-c'/T})^L-1\right].          \tag{9}
$$
This proves (7) by taking the limit. Fixed finite range
ensures the compatible subsequence gives the full
thermodynamic density. Zero temperature follows by
the same comparisons for minima.

In the spin thermodynamic limit the seam and parity
restriction cost zero per cell. For example either
parity can be forced by toggling a single mode, at
bounded energy and with a bijection of configurations.
Thus the free energy drop is the integral with measure
$dk/(2\pi)$ of half the sum of
$u\log(1+\exp(-|h_j(k)|/u))$ over signed eigenvalues
$h_j(k)$. The factor one half counts the Majorana
degrees of freedom. Rescaling by $u/|v_r|$ at each
simple zero gives $\pi/(24|v_r|)$ in the coefficient
of $u^2$ as in the [thermal
integral](../small_marker_order_20261219/THERMAL.md#thermal-integral-including-coincident-crossings).
The errors in (7) are $o(\Delta u^2)$ in this window.
Concavity and secants at $(1\pm q)T$ followed by
$q\downarrow0$ give the entropy formula.

## Rescaled levels and trace

Write $e_X=f_X(0)$. Along $J\to\infty$ with $J^2\eta\to0$
the levels of $(J/\Delta)(H-Jf(0))$ agree, up to $o(1)$
at every index where either list lies below any fixed
upper bound, with those of $b$ copies of $J(X-Je_X)$.
For every fixed $z>0$,
$$
 \frac1b \operatorname{Tr}\exp[-z(J/\Delta)(H-Jf(0))]
       -\operatorname{Tr}\exp[-zJ(X-Je_X)]\longrightarrow0 .     \tag{10}
$$
The comparison retains the actual momentum offsets on
each finite grid. It does not require them to converge.

Indeed the number of one-particle energies below $x$ is
at most $C(1+J x)$ in either twist by simplicity and
compactness. A mode of energy $O(1/J)$ suffices to fix
the parity. The sum of negative bands is continuous,
piecewise analytic with bounded slope jumps, so integration
by parts gives Fourier decay $O(j^{-2})$. Both sea energies
are within $O(1/J)$ of the bulk total by summing the
nonzero Fourier modes at multiples of $J$. Hence the
rescaled spin minimum stays bounded and so does its
centred trace at fixed $z$, using the level count to
sum the excitation factors. Each defective comparison
block costs at least $c' Jm/\Delta$ above the scaled
spin minimum before errors. The comparison errors
including the change of centre in (7) are $O(J^2\eta)$.
Min–max proves the level statement. In (9) at
$T=\Delta/(zJ)$ the additional binomial factor tends
to zero, proving (10).

These statements identify a window with the specified
free dispersion. The different crossing velocities need
not agree. The estimates leave the infrared behaviour
at fixed couplings open.

Codex GPT-6, 2026-12-19. No independent review.

## Certified velocities

The following are rounded summaries of the [interval
output](speeds.txt). Put $H_*=\max|h_{ij}|$. Speeds
refer to the order-$\lambda^2$ coefficient in **cell**
momentum. The product in the fourth column also removes
the effect of the large integer convention for the walk,
since multiplying the walk, mass, field and price by
a common factor divides the transfer by that factor.
This normalization leaves the contact fixed.

| Bits | Minimum speed | Maximum / minimum | $H_* \min \lvert v\rvert$ | $D_*$ |
|---:|---:|---:|---:|---:|
| 2 | $6.37\,10^{-10}$ | 1 | $3.82\,10^{-9}$ | $8.22\,10^8$ |
| 4 | $6.81\,10^{-15}$ | 1.51345 | $3.27\,10^{-13}$ | $1.28\,10^{14}$ |
| 6 | $1.76\,10^{-32}$ | 3.81608 | $3.53\,10^{-22}$ | $6.39\,10^{31}$ |
| 8 | $2.24\,10^{-55}$ | 5.20895 | $3.41\,10^{-34}$ | $6.08\,10^{54}$ |

Here the normalized minimum is an emergent velocity,
distinct from the [input tolerance](RADII.md). The
asymptotic windows in (8) and (10) have no guarantee
of a practical onset. The table excludes a common speed
in these free bands for $n=4,6,8$.

Write $S=(B+B^t)/2,\ K=(B-B^t)/2$, $M(t)=t S+i K$.
At a positive zero of $q(t)=\det M(t)$ let
$d(t)=\operatorname{tr}\operatorname{adj} M(t)$.
The simple soft eigenvalue has derivative $q'(t)/d(t)$
by factoring out all the other eigenvalues. The excitation
matrix is $-8\det(D_{\rm joint})\cos k\,M(-\tan k)$
in its alpha block, so the speed is
$$
       8\det(D_{\rm joint})\sqrt{1+t^2}\,|q'(t)/d(t)|.
$$
The other sign and the two half periods give the same
absolute speed four times by transposition and sign
reversal. Thus each positive tangent contributes
$\pi/(6|v|)$ to $D_*$. Run `python3 speeds.py`
with [python-flint](requirements.txt) in under a second.
The [verifier](speeds.py) uses 1024-bit Arb intervals.
It interpolates $q,d$ from the first two characteristic
coefficients at $0,\ldots,n$, bisects each sign bracket
180 times and checks the speed enclosures are positive
and pairwise disjoint for distinct positive tangents.
