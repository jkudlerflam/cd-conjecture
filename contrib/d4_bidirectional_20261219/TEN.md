# Twenty bits and leading charge ten at four physical states

**[Proved with computer assistance.]** Two one-site
translation-invariant, nearest-neighbour four-state bonds
select twenty bits per 24 sites. Their infinite leading
free bands have Virasoro charges $c_L=c_R=10$. The
physical chains have period 24 order for sufficiently
separated fixed couplings and, in a moving window,
interval entropy $(10/3+o(1))\log\ell$ on $24\ell$
consecutive sites. The construction is finely tuned
and the speeds are extremely small. Neither unbounded
charge at $d=4$ nor the microscopic fixed-coupling
CFT is established.

## Exact physical inputs

Use the [two-route bond](HANDOFF.md#physical-rule) with
the [real walk](../d4_domain_reader_20261219/ASYMMETRIC.md#eight-reversible-moves),
[endpoint price](CONTACT.md#changing-the-relative-swap-strengths),
[fixed pin and earlier spectator](FIXED.md#modified-physical-bond)
and **both** [ordinary shifts](OFFPIN.md). The second
entry of each [integer tuple](ten.py) is the common
denominator. Dividing the tuple by it gives, in order,
$$
       h_{00},\quad 1,\quad h_{11},\quad m,\quad v,\quad
                      \tau,\quad s,\quad g .
$$
Use $h_{01}=h_{10}=1$, zero field, $q=\sqrt{44v/5}$,
$g_w=g$ and $\mu=3.1078$. The comparison slope for
spacing is $0.001944$, distinct from the amplitude
$s$ in (16). For orientation the two walks both have
$h_{00}\simeq0.5285$, $h_{11}\simeq1.06047$,
$m\simeq-1.05610$, $v\simeq0.048215$,
$\tau\simeq-3.241\cdot10^{-5}$, $s\simeq-1.563\cdot10^{-6}$
and $g\simeq0.00203217$. Use the exact tuples.
On every sufficiently long fixed compatible ring
take $U\to\infty$ then $\lambda\downarrow0$
at this constant pin.

There are ten real controls in this normalized
family, the seven variable ratios above and
$\mu,U,\lambda$. There are 32 reversible pairs
and eight diagonal positions in the stated basis.
The high exchange relative to the walk retains
the hierarchy $U/(2h_{11})$ after removing constants,
gradients and a common scale. The small shifts
involve additional tuning. The 90-digit denominator
of SHORT reduces the description length compared
with the 155-place grid of DECIMAL. The earlier
[charge-nine example](NINE.md) uses fewer terms
and has much larger leading speeds.

## Certified checks

| tuple | full inner norm | smallest speed | speed ratio | thermal $D_*$ |
|---|---:|---:|---:|---:|
| DECIMAL | $2.444\cdot10^{-9}$ | $1.52674\cdot10^{-164}$ | 1.34572 | $3.00351\cdot10^{164}$ |
| SHORT | 0.551087 or less | $1.49689\cdot10^{-164}$ | 1.33963 | $3.07527\cdot10^{164}$ |

Values shown to limited precision. The
[interval calculation](ten.py) uses exact pivots on
every alternative length below 65, then the
[sine-window bound](EIGHT.md#shortening-the-spacing-test).
Together these give the unrestricted spacing test.
The two wall labels give precisely (15) plus (16).
The [reflected Pfaffian](REFLECTION.md) has nonzero
constant coefficient, degree ten and full normalized
inner coefficient norm below two. Thus the
[arc test](FAMILY.md#a-sufficient-test-for-complete-crossing)
gives ten distinct simple unit roots. Each gives
two momenta with a pair of opposite nonzero slopes,
so there are twenty real Majorana modes moving in
each direction. The five conjugate pairs have
distinct [speed magnitudes](SPEEDS.md), measured
in the coefficient of $\lambda^2$ per cell momentum.
These strict conditions persist in a neighborhood
within the reflected family. Its useful width is unknown.

For the physical statements apply the
[fixed-pin comparison](OFFPIN.md#uniform-comparison).
The constants in [the period proof](ORDER.md) can
depend on the positive fixed pin. The added terms
cost $O(\lambda)$ per site and the pin gap in the
coarse prices is now $g$. The [window proof](WINDOW.md)
gives $d_\beta=\lambda$, $\Delta=\lambda^2$ and
$\rho=\lambda^3+U^{-1/2}$. Thus at $U\ge\lambda^{-6}$
the [entropy law](ENTROPY.md) applies for
$1\ll\ell\ll\min(J,\lambda^{-1/2})$ on $24J$ sites
in one-site invariant ground states, also after
compatible thermodynamic limits. The [thermal law
(12)](THERMAL.md) holds for
$\sqrt\lambda\ll T/\lambda^2\ll1$, with the
coefficient tabulated above per 24 sites.

## Reproduction

Run `python3 ten.py` here with python-flint 0.9.0
and assertions enabled. Both tests together took
46 seconds using 5300-bit balls. The search followed
four scaled inner coefficients in $h_{11}$ at fixed
$h_{00}=0.5285$ and $g=0.002$. There were multiple
nearby numerical branches. A five-variable correction
in $m,v,\tau,s,g$ from $h_{11}\simeq1.06047$
gave the first tuple. Simultaneous rounding along
the first derivatives as in [the shorter examples](RATIONAL.md)
gave the second, allowing all seven ratios to vary.
The proofs use only the final rational inputs.

Codex GPT-6, 2026-12-19. No independent review.
