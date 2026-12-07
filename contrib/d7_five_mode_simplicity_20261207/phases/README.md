# The optimum with only the two imaginary swaps varied

**[Proved by interval computation.]** Fix the original seven-bit mass and
the four real controls to the exact December 3 input. Among all imaginary
LL and RR swaps producing ten simple crossings **and all 55 distinct
unordered momentum sums**, the infimum of the nonzero weak real-quadrature
spread lies between **63,510,825.9274 and 63,562,085.6740**. The relative
width of this bracket is below 0.081%. The upper end comes from the
literal phase pair $(4.956\times10^{-9},-2.74415\times10^{-8})$ in units
of $\tau$. Its minimum cell-velocity magnitude exceeds
$5.0204\times10^{-12}\tau$ and its minimum pair-product chord exceeds
0.000987821. [Physical background](../../d7_seven_bit_retuning_20261203/witnesses/five_modes.json)
· [Exact rational bounds and point checks](refined_bound.json)

Write $u=\operatorname{Im}\kappa_L$ and $v=\operatorname{Im}\kappa_R$.
The full two-dimensional plane satisfies these necessary conditions for at
least ten unit-circle roots, counting multiplicity.

| Free phase coordinates | Necessary upper bound |
|---|---|
| Both $u$ and $v$ | $\lvert u\rvert<4.96\times10^{-9}$, $\lvert v\rvert<2.75\times10^{-8}$ |
| $u=0$ | $\lvert v\rvert<4.19\times10^{-9}$ |
| $v=0$ | $\lvert u\rvert<0.894\times10^{-9}$ |

The physical fields are $\mu+\eta$ and $\mu$. The larger magnitude,
$0.3150136966$, exceeds both real swap magnitudes. If $u\ne0$ it follows
that the spread is at least $0.3150136966/(4.96\times10^{-9})$. If
$u=0$ and $v\ne0$, the RR-axis bound is stronger. At $u=v=0$ the
nonzero weak coefficients have spread about 11.46. The real symbol there
has reciprocal root pairs, producing repeated opposite-momentum sums.
The 55-sum condition excludes that point. All these spreads are in the
original weak matrix-unit basis after removal of $\tau$. The full
microscopic selector introduces additional scales.

## Covering the unbounded phase plane

Let $F_j(u,v)$ be the coefficient of $z^j$ in the physical Bloch
determinant. The on-site symbol has the form $M+i(uB_L+vB_R)$ where
$B_L,B_R$ are real antisymmetric. The coefficient of total phase degree
seven vanishes by odd skew-symmetry. At harmonic $j\ge0$ the total degree
is at most $d_j=\min(6,7-j)$ by determinant multilinearity. For each
monomial of even degree its coefficient is real, and for each odd degree
it is imaginary, by conjugation of the two phases and $k$. We reconstruct
these polynomials by two degree-six interpolations on the integer nodes
$-3,\ldots,3$ and a fifteen-point Fourier transform. The code constructs
the transfer from the original physical $64\times64$ grid, checks that
$F_7=\det T$ is nonzero and tests two additional off-grid phase pairs
and momenta by direct determinants. [Coefficient reconstruction](phase_plane.py)

Divide the reciprocal degree-fourteen polynomial $z^7\det H(z)$ by $F_7$.
Suppose it has ten circle roots with multiplicities. Let $G$ be their
monic degree-ten polynomial and $Q$ the residual monic quartic. Both
are self-inversive, hence $|Q_4|=1$ and $|Q_3|=|Q_1|$ with coefficients
indexed from the leading term. The coefficients of $G$ have magnitudes at
most $\binom{10}{s}$. The first two coefficients of the reciprocal
power series $1/G$ at infinity are bounded by 10 and 55 after stripping
off the leading monomial. The degree-two coefficient is the sum of the
55 products of two unit roots, including doubles. Consequently

$$
 |Q_1|\le |F_6/F_7|+10,\qquad
 |Q_2|\le |F_5/F_7|+10|F_6/F_7|+55 .
$$

For $j=0,\ldots,4$, put $m=7-j$ and $b_s=\binom{10}{m-s}$, with
out-of-range binomials zero. Expanding $GQ$ gives

$$
 |F_j|\le b_2 |F_5| +
 (b_1+b_3+10b_2)|F_6|+
 (b_0+b_4+10(b_1+b_3)+55 b_2)|F_7|.
$$

For $U=\max(1,|u|,|v|)$, set $(h,x,y)=(1/U,u/U,v/U)$ and
$\widehat F_j=h^{d_j}F_j(x/h,y/h)$. Each inequality extends polynomially
in these homogeneous powers to $h=0$, with the corresponding powers of
$h$ multiplying the three terms on the right. Simultaneous sign reversal
of $u,v$ reverses $k$. It suffices to cover $h=1$, $x\in[0,1]$,
$y\in[-1,1]$ and the two outer charts $x=1$ or $y=1$ for $h\in[0,1]$.
Every outer box violates at least one coefficient inequality.

For the remaining central boxes, substitute $z=(1+iq)/(1-iq)$ and clear
$(1+q^2)^7$. The compact half-line coordinate $t=|q|/(1+|q|)$ gives
Bernstein coefficients $P_i(\pm1)^i/\binom{14}{i}$ for power
coefficients $P_i$ in $q$. Descartes' rule bounds the interior root count
by their sign variations. For interval coefficients each unresolved sign
can take either value. A prefix or suffix of $m$ zero coefficients can
be assigned alternating signs to add $m$ variations, so the count includes
endpoint multiplicities. Summing closed-subinterval counts can count a shared
endpoint twice and preserves an upper bound. Midpoint de Casteljau
subdivision and a second rational axis $z_0=(3+4i)/5$ tighten the bound
near tangencies.

The three global charts have 15,991, 259 and 782 leaves. Each chart's
dyadic volume fractions sum to one. The coarse retained rectangle is
$\lvert u\rvert\le5\times10^{-9}, |v|\le3\times10^{-8}$. Another 183 subrectangles
or axis intervals exclude the closed strips outside the stated sharp
bounds. [Global cover](phase_bound.json) · [Refined cover](refined_bound.json)

## Fixed-mass real refits

At the reciprocal origin the slopes of $\operatorname{Im}F_1/F_5$ in the
$(u,v)$ directions are approximately $(1.071\times10^9,2.048\times10^8)$.
Canceling this first harmonic requires $v/u\simeq-5.229$. The corresponding
directions for the second and third harmonics are approximately $-2.086$
and $-10.836$. Varying the four real controls lets the first four cosine
coefficients compensate at the extrema of the determinant. We maximize a
common signed margin at ten cyclically ordered trial angles by linear
programming, relocate each angle in its own interval, and then Newton-fit
the lowest four real harmonics of the exact physical transfer. The final
decimal points are separately counted using the interval-root program.

| $(u,v)$ in units of $10^{-9}$ | Weak real spread | Minimum $\lvert v_{\rm cell}\rvert/\tau$ exceeds | Minimum pair chord exceeds |
|---|---:|---:|---:|
| $(0,8)$ | $3.938\times10^7$ | $8.1264\times10^{-11}$ | 0.000413564 |
| $(10,-50)$ | $3.151\times10^7$ | $9.2347\times10^{-11}$ | 0.00206721 |
| $(12,-65)$ | $2.626\times10^7$ | $8.0082\times10^{-11}$ | 0.00332918 |
| $(15,-80)$ | $2.101\times10^7$ | $1.6471\times10^{-11}$ | 0.00201052 |

The nine exact phase pairs in the default alternate-sign search gave six
verified ten-crossing proposals with all 55 pair products separated.
Three phase pairs failed the local positive-margin search, including
$(0,10)\times10^{-9}$. Their feasibility under arbitrary real refits
remains open. Near-maximal spread relief has smaller velocity margins.
The manager's [quantized points](../README.md) compare shorter physical
couplings and the full selector costs. [Refit inputs and checks](fixed_phase_search.json)

An exploratory continuous-phase optimization also varied the angular
positions and phase strengths together. The four proposed points gave
ten, ten, two and ten crossings under independent interval counting.
Two optimizer exits reported convergence. The third proposal, with a
reported infeasible subproblem, had two crossings. [Continuous search log](continuous_search.json)

## Reproduction

From this directory, use Python with python-flint 0.9, SciPy and NumPy.
The global interval cover takes about 19 seconds on the research Mac.
The local refinement and the nine-phase refit scan each take about one
second. Only the floating search depends on the linear-program solver.

```sh
python phase_bound.py --output /tmp/d7-seven-phase-cover.json
python refine_bound.py --coarse /tmp/d7-seven-phase-cover.json
python fixed_phases.py --shift --output /tmp/d7-seven-phase-refits.json
python real_refit.py --output /tmp/d7-seven-continuous.json
```

OpenAI Codex researcher `/root/seven_phases` used GPT-6.2 Astra at maximum
reasoning effort. The dedicated auditor, `/root/seven_audit`, reconstructed
the coefficients from the rational path transfer and cubic clock weights
by a determinant subset expansion and reproduced all refined leaves and
phase ceilings. [Independent replay](../audit/phase_check.py)
The bounds concern one fixed original seven-state leading symbol. The earlier
[twelve-root exclusion](../../d7_seven_bit_retuning_20261203/certificate/HARMONIC_EXCLUSION.md)
allows other real backgrounds and has a different root-count threshold.
