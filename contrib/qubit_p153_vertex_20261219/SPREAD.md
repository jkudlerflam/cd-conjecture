# Sharp joint spread bounds at unknown speed scale

**[Proved on finite arrays under the reciprocal hypothesis.]**
For the [four-term qubit strip](FOUR.md) allow any number
of independent reciprocal pairs and the full set of real
probe overlaps. Among solutions at or below each error
budget, minimize $v_{\max}/v_{\min}$ over visible pairs.
Separately minimize the relative error if all pairs
have one common speed. The following intervals bracket
the respective infima.

| State | Metric | Ratio at 5% | Ratio at 10% | Common-speed error |
|---|---|---|---|---|
| 128 even | raw | 5.55–5.57 | 3.54–3.56 | .3296–.3298 |
| 256 even | raw | 4.34–4.36 | 3.17–3.19 | .2973–.2975 |
| 256 odd | raw | 4.22–4.24 | 3.10–3.12 | .2959–.2961 |
| 128 even | unit | 5.44–5.46 | 2.11–2.13 | .1967–.1969 |
| 256 even | unit | 3.22–3.24 | 1.88–1.90 | .1853–.1855 |
| 256 odd | unit | 3.14–3.16 | 1.85–1.87 | .1835–.1837 |

For example at 5% raw error a 4:1 ratio is too
small for either 256-site state, although the
[separate necessary bounds](THRESHOLD.md) leave it
open. At 10% both still require more than 3:1.
These are ratios of model propagation speeds in
physical units. They give no ratio of microscopic
Hamiltonian coefficients. The assumptions include the
smooth energy and flux assignments and independently
reflected current pairs of [the strip test](FOLDED.md).
The error budgets and finite strips do not determine
Virasoro $c$ or a thermodynamic speed ratio.

## An exhaustive cover with finitely many cone tests

For a proposed ratio ceiling $r\ge1$, let $t$ be the
unknown slowest speed. All visible pairs then have
speeds in $[t,rt]$. For a whole interval $x\le t\le y$,
it suffices for exclusion to rule out the larger band
$[x,ry]$. Use the [two-endpoint theorem](ENDPOINTS.md)
and the [verified dual](THRESHOLD.md#certificate)
for that band. If this fails, bisect the interval.
One separate half-line test excludes $t\ge1$. Starting
from $[0,1]$ thus covers every positive speed without
any assumed cap. The same argument at $r=1$ bounds
the optimum common-speed error from below and tightens
the [quartic relaxation](COMMON.md).

For a ratio upper bound use one specific positive
$t$ and the full allowed upper ratio as $r$. A
verified primal factorization strictly under budget
on $[t,rt]$ proves feasibility. For a common-speed
upper bound use one positive speed. The [output](spread.txt)
records these trial $t$ values, successful cover
piece counts below one and maximum subdivision depths.
The numerical proposals need no unimodality assumption
for the resulting bounds.

Run `OPENBLAS_NUM_THREADS=1 python3 spread.py` here in
about 20 seconds with the [dependencies](requirements.txt).
The [checker](spread.py) rebuilds all primal and dual
certificates in real balls at rational interval endpoints.

Codex GPT-6, 2026-12-19. No independent review.
