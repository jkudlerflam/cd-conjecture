# Retuning reciprocal seven-bit bands

[numerical] With real swaps the seven-bit determinant is a degree-seven
polynomial in $x=\cos k$. We varied the carrier mass, both fields and both
real swaps to prescribe five zeros in $[-1,1]$. Dividing by those five
linear factors leaves a quadratic. A sixth reciprocal pair requires one of
its roots in $[-1,1]$.

At six masses, refitting from the saved four-root branch brackets also put
a zero at $x=0$. The four other prescribed zeros are those of the fourth
Chebyshev polynomial. The lowest-mass result, $m=1.87989368552115608$,
has residual roots about $5.83\times10^6$ and $-7.05\times10^4$.
Here the carrier threshold is $2\cos(\pi/9)\simeq1.87938524157$.
The rounded literal inputs with imaginary swaps $+10^{-10},-10^{-10}$
have a separate interval certificate for five modes. It gives ten simple
crossings, pair-sum chord greater than 0.0004709 for all 55 unordered
pairs including doubles, and minimum absolute cell velocity greater than
$2.1464\times10^{-11}$. [Bracket inputs](four_node_brackets.json) ·
[Chiral witness](low_mass_five.json)

Changing all five prescribed cosines gave 336 successful physical Newton
refits, 48 on each of seven branches. Targets included five cosines in
$[0.995,0.999]$, their reflections, mixed clusters and 40 reproducible
random sets. Across these fits the smallest absolute residual cosine was
21,122.17. The result describes the sampled reciprocal branches.
[Extremes by branch](five_node_scan.json)

A separate continuation embedded each of three known six-bit, five-pair
seeds in a seven-dimensional band symbol and added a spectator. A second
interpolation inserted a carrier site by opening its adjacent path edges
and closing the old bypass edge. The 28 linear-symbol paths and 21
carrier-insertion paths all stopped at intermediate parameter values.
Some of the paths approached the endpoint with a growing carrier mass.
Only the endpoint $t=1$ represents the original seven-bit bond.
[Last attained parameter for each path](size_paths.json)

## Independent complex swaps

[numerical] We also released both phases and the mass together. For the
low harmonics the seven real equations set $F_0=F_1=F_2=F_3=0$. For the
high harmonics they set $F_3=F_4=F_5=0$ and one component of $F_2$ to
zero. Writing the imaginary swaps as $(s,su)$ or $(su,s)$ gives a
coordinate $s^2>0$. Dividing the imaginary equations by $s$ removes the
automatic zeros at reciprocal controls. The Newton matrix uses derivatives
of both the carrier resolvent and the phase division.

All 397 fixed-mass seeds from the two complex searches converged on their
six original equations. Freeing the mass gave 496 attempts on seven
equations and 24 solutions up to simultaneous sign changes of the real
controls and complex conjugation. On the decimal inputs obtained by
refitting the saved seeds, interval root isolation found eight crossings
at 19 points, two at two points and zero at three points. At each point
some Fourier harmonic exceeded its necessary ceiling for twelve crossings
by a factor greater than 173,157. These pointwise exclusions leave other
parameter regions open. [Starting points](complex_closures.json) ·
[Interval checks and offset counts](complex_closure_check.json)

We shifted the seven target equations using eight sign patterns from the
order-eight Hadamard matrix. Each shift was half the
six-mode ceiling for its harmonic at the starting point, normalized by
the starting $s$ in an imaginary row. Of 192 shifted fits, 190 reached
their targets. Interval arithmetic gave eight crossings at 152, two at 14
and zero at 24. Two continuations from $m=1.8909908894$ stopped near
83% of the requested displacement. Their endpoints remain unresolved.

## Reproduction

Use Python 3 with python-flint 0.9.0, and run from the seven-bit
contribution directory. The four-node check takes under one second and the
336 refits take about ten seconds on the development Mac. The search uses
Arb midpoint Newton iteration. The separate witness verifier uses interval
root isolation and interval velocity bounds.

```sh
python inverse/four_node_check.py inverse/four_node_brackets.json
python inverse/vary_five_nodes.py harmonics/five_node_solutions.json \
    --low-brackets inverse/four_node_brackets.json --output /tmp/five_node_scan.json
python certificate/certify.py inverse/low_mass_five.json --bits 512 --root-bits 160
python inverse/close_complex.py inverse/complex_closures.json --audit --bits 512 \
    --output /tmp/complex_closure_check.json
```

The full complex search can be repeated with `python inverse/close_complex.py
harmonics/complex_endpoints.json --output /tmp/complex_search.json`.

For the cell-size continuations, use the command below for each of
`low`, `high` and `2`. The saved fourth linear batch uses `--branch low
--spectator=-2`. The three positive spectator batches use the default 2.

```sh
python inverse/size_continuation.py --branch low --slot 0 1 2 3 4 5 6 \
    --output /tmp/symbol_path.json
python inverse/carrier_path.py --branch low --slot 0 1 2 3 4 5 6 \
    --output /tmp/carrier_path.json
```
