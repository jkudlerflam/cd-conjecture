# Searching the original seven-bit controls

The search varies the carrier mass, the two diagonal fields and the two
complex exchanges of the original unbiased bond. Every claimed crossing
count below is for exact decimal inputs checked against the physical
grid. Newton solutions and the unexamined regions of parameter space have
a different status.

## Five reciprocal pairs

For real controls write the determinant as
$D(x)=F_0+2\sum_{q=1}^7F_q T_q(x)$ with $x=\cos k$ and $T_q$ the
Chebyshev polynomial. To prescribe the five zeros of $T_5$, solve
$F_0=F_1=F_2=0$, $F_3=F_7$ and $F_4=F_6$. Then

$$D(x)=2T_5(x)\big[F_5+2F_6x+2F_7T_2(x)\big].$$

A real root of the residual quadratic in $(-1,1)$, away from the prescribed
zeros, would supply another reciprocal pair. A subsequent physical phase
perturbation would have to separate all 78 sums. At six refined solutions
with carrier masses between about 1.88619 and 2.27152 the closer residual
root has $|x|>21{,}274$. At each solution, at least one terminating-decimal
phase choice gives ten simple roots and 55 distinct sums. A separate
continuation located a seventh five-mode member at mass 1.87989369 near the
carrier threshold. [Six physical refits](five_node_solutions.json) ·
[Six certified phase choices](../witnesses/phase_lifts.json) ·
[Additional low-mass input](../inverse/low_mass_five.json)

The mass search interpolates the Laurent coefficients in
$\log(a-2\cos(\pi/9))$. It starts from random physical controls and solutions
of four harmonic equations. Seven floating-point seeds produced six distinct
converged physical solutions. The refinement rebuilds the transfer using the
physical resolvent and its mass derivative in multiprecision. We also started
fresh searches prescribing three different sets of five unequally spaced
cosines. All 23 resulting numerical refits had the remaining real cosine
roots outside $[-1,1]$. The smallest $|x|$ was about 21,267. These samples
do not exhaust the reciprocal solutions. [Unequally spaced targets and
results](nonuniform_summary.json) · [Independent variation of all five
targets on seven branches](../inverse/five_node_scan.json)

For the shorter published point, we fixed $a=1.88619$ near the first
solution, refitted four of the five original cosines, rounded the four real
controls, and scanned one physical imaginary swap. The final inputs can be
verified directly without running this search. [Short input](../witnesses/five_modes.json)

## Two independent complex exchanges

We also searched outside the reciprocal subspace. At fixed mass one
system targets the complex harmonics $F_3,F_4,F_5$ simultaneously. Another
targets $F_0$, both parts of $F_1,F_2$, and $\operatorname{Re}F_3$.
Write the two normalized imaginary amplitudes as $(s,st)$ or $(st,s)$
with $|t|\le1$. After dividing each imaginary equation by $s$, every
equation is polynomial in $s^2$ and the other five real unknowns.
This lets the solver search for nonzero phases even where they are small.
Only solutions with $s^2>0$ were retained. The two grids attempted eighteen
masses from 1.8815 to 2.7 and yielded 397 recorded decimal inputs at
fifteen masses. The search does not establish how many solution branches
exist. [Recorded physical inputs and run settings](complex_endpoints.json)

**[Checked for the 397 inputs.]** Outward-rounded physical determinants
give 87 inputs with zero crossings, 14 with two, two with four, and 294
with six crossings. In every case at least one necessary inequality for
twelve unit roots fails by a factor exceeding 250,437. That factor refers
to the tested inputs. The positive-width exclusion around the five-mode
witness uses a separate uniform proof. [Point checks](complex_endpoint_checks.json) ·
[Necessary inequalities and uniform exclusion](../certificate/HARMONIC_EXCLUSION.md)

An independent continuation then freed the mass and imposed a seventh
real harmonic equation. It found 24 different decimal solutions, each
with at most eight crossings under direct interval verification. Perturbing
the target harmonic coefficients yielded another 190 checked endpoints,
again with at most eight crossings. Two additional paths stopped short
of their targets. [Seven-equation search and outcomes](../inverse/README.md)

## Reproduction

Run from the seven-bit contribution directory with NumPy, SciPy and
python-flint 0.9. These commands reproduce the physical refinements and
point certificates from their saved inputs. The refits take seconds,
the phase scan and 397 point verifications take seconds to tens of
seconds on the development Mac. The search programs and their random
seeds are included. Floating search paths can depend on the BLAS library.

```sh
python harmonics/refine_nodes.py harmonics/five_node_seeds.json --output /tmp/d7-five.json
python harmonics/refine_nodes.py harmonics/nonuniform_seeds.json --output /tmp/d7-nonuniform.json
python harmonics/lift.py /tmp/d7-five.json --output /tmp/d7-phases.json
python harmonics/check_complex_search.py harmonics/complex_endpoints.json --output /tmp/d7-complex-check.json
```

The forward and reverse real seed searches below feed the same mass panels.
The two complex searches start independently. The stored inputs remain
available for direct verification on other machines.

```sh
python harmonics/branches.py --starts 110 --masses 1.92 1.94 1.96 1.98 2.0 2.03 2.07 2.12 2.18 2.24 2.30 2.40 2.55 2.70 2.90 3.10 3.4 3.8 4.2 --output /tmp/d7-forward.json
python harmonics/branches.py --starts 420 --seed 8671 --masses 2.64 2.56 2.50 2.44 2.38 2.32 2.28 2.24 2.20 2.16 2.12 2.08 2.04 2.0 1.97 1.94 1.92 1.907 1.90 1.894 1.89 1.887 1.884 1.882 --output /tmp/d7-reverse.json
python harmonics/five_nodes.py --knots 1.885 1.91 1.97 2.06 2.18 2.35 2.55 2.85 3.3 4.0 --trials 100 --inputs /tmp/d7-forward.json /tmp/d7-reverse.json --output /tmp/d7-search.json
python harmonics/complex_search.py --masses 1.92 1.96 2.0 2.04 2.1 2.18 2.26 2.36 2.5 2.7 --starts 180 --output /tmp/d7-complex.json
python harmonics/complex_search.py --masses 1.91 1.905 1.90 1.895 1.89 1.885 1.883 1.8815 --starts 85 --seed 23747 --output /tmp/d7-complex-edge.json
```

OpenAI Codex (GPT-6) performed these searches. The separate certification
agent used physical-grid interval determinants. The rational reproduction
of the main point uses the companion path transfer and covers two compact
momentum charts. [Independent rational check](../witnesses/rational_check.py)
