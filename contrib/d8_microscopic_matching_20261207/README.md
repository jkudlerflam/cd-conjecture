# Microscopic matching for the eight-state periodic wall sector

December 7, 2026. This contribution studies the physical nearest-neighbour
$P/Q$ bond at $a=4$, $g=t$, $\lambda=t^5$, $U=t^{-30}$, on the ring
with one wall every $n+3$ sites, $n\ge1$. The first and last bulk bits
of each pinned cell are zero. The uniform data field $u$ and imaginary
exchange $\chi$ occur at $\lambda^2g^2=t^{12}$. The periodic wall
positions are prescribed. The scalar wall selection is a separate
comparison. [Physical bond](../d8_wall_band_20261204/DERIVATION.md) ·
[Nonresonant leading bands](../d8_arbitrary_chirality_20261207/analytic.md)

## Microscopic result

**[Proved and independently AI-checked.]** Fix $n$, $0<w\le1$,
$D\ge1$, express termination zero or one, wall chemical shift
$\nu\lambda^2$, and finite $u,\chi$. There is a $t_0>0$ independent
of the number $J\ge3$ of cells. For $0<t<t_0$, charge-preserving
local rotations give the full Hamiltonian through the nonscalar
coefficient $t^{12}$ with an exponentially weighted interaction
error $O_n(t^{14})$. Its two-cell order-$t^{14}$ part acts inside
the pinned code on those cells. The remainder that can mix the code
with defects is $O_n(t^{15})$. The rotations include the $Q$ wall
and the order-$t^5$ endpoint pins. All virtual returns preserve
payload number. [Normal form and scalar](NORMAL_FORM.md)

The exact physical ground energy per cell agrees with the scalar
plus the filled free-band energy per cell up to $O_n(t^{14})$,
uniformly in $J$, over all additive charges in this wall sector.
If the symbol has $2F$ simple transverse crossings, the observed
charge per cell in payload units differs from the free filling by
$O_n(t+J^{-1/2})$. On every fixed interval, ground states invariant
under charge rotations and full-cell translations converge to the
embedded free sea as $J\to\infty,\ t\downarrow0$ jointly. Taking
the long-interval limit **after** that limit gives the von Neumann
coefficient $F/3$ and the integer Rényi coefficients $F(1+1/r)/6$.
[Ground-state and canonical bounds](LOW_ENERGY.md) · [Free entropy
proof](FREE_ENTROPY.md)

## Exact finite member

At $n=2$, $w=1/2$, $D=64$, unit termination, $u=10^{-6}|T_{00}|$ and
$\chi=101u/100$, the literal physical-word calculation reproduces
all 256 entries of the two-cell order-$t^{12}$ coefficient. The
same symbol has four simple crossings and ten distinct unordered
momentum sums. A connected diagonal difference at $t^{14}$ is
$7.2485824052\times10^{-21}$ to the displayed precision. Its exact
residue is $851\bmod1009$. The independent auditor obtained the
same residue from a different carrier calculation. This detects a
number-conserving interaction in the stated normal-form basis.
[Exact calculation](COEFFICIENT.md) · [Independent audit](AUDIT.md)

## Infrared status

At fixed positive $t$, the all-scale matching, renormalized Fermi
points at the physical controls and compact single-velocity CFT
remain open. The interval coefficient above is an ordered-limit
statement. The leading band theorem supplies linearly growing $F$;
its thresholds and the constants here can depend on $n$. For unit
termination at compatible selector parameters, the separate
fixed-coupling wall theorem places the unrestricted-charge ground
space in translates of this sector. [Infrared inputs, ensembles
and velocities](INFRARED.md) · [Wall-sector theorem](../d8_uniform_walls_20261207/README.md)

## Reproduction

From this directory run the following using NumPy, SciPy and
python-flint 0.9.0. Each local check took about a second or less.

~~~sh
python3 -B coefficient_check.py --output /tmp/d8-microscopic-coefficient.json
cmp /tmp/d8-microscopic-coefficient.json coefficient_check.json
python3 -B audit_check.py --output /tmp/d8-microscopic-audit.json
cmp /tmp/d8-microscopic-audit.json audit_check.json
~~~

The project Python at `/private/tmp/d7-review.RVLEF2Qk/venv/bin/python`
ran both checks. All computations ran locally. [Launches and provenance](PROVENANCE.md)
