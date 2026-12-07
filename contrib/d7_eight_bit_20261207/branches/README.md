# Five reciprocal pairs at ordinary carrier gap

**[Proved by interval computation, independently checked.]** The fastest
large-gap input in this search has carrier mass **2.0569686407**, exactly
ten simple crossings in the sixth ordered band, and 55 distinct unordered
pair sums. Its minimum normalized speed exceeds
$1.87361893998\times10^{-14}$ and its minimum pair-product chord exceeds
$0.0010885306224$. The physical couplings below are exact in weak units.
[Literal input](faster_short.json) · [Independent grid and inertia check](../audit/faster_short_grid.json) ·
[Independent rational certificate](../audit/faster_short_rational.json)

| L1 field | R1 field | LL swap | RR swap |
|---:|---:|---:|---:|
| −0.004138140414216 | −0.005852336793752 | $-0.003221134539169-2.5064\times10^{-13}i$ | $0.02593479252314+2.3941\times10^{-12}i$ |

The carrier gap is $0.1548556081\ldots$ in walk units. Setting
$\nu=12/7$, $g=\lambda=10^{-6}$, and the illegal-pair penalty to zero
gives a sector-selection margin greater than $0.00185526055$ per wrong
cell on rings of length divisible by nine. The speed uses cell momentum
and the energy unit $\tau=3.64745084375\ldots\times10^{-28}$. The
weak complex-amplitude spread is 8.05145. Splitting the two complex
swaps into real Hermitian quadratures gives a weak spread of
$1.03474\times10^{11}$ and a full generator spread of
$2.04457\times10^{40}$. The bond has 11 off-diagonal transition supports
and 13 nonzero real off-diagonal Hermitian generators. The enhanced
speed comes from reshaping the five cosine roots and choosing both
exchange phases using their five-by-two momentum response.
[Two prescribed shapes and 72 checked phase choices](faster_refit.json)

**[Proved by interval computation.]** At this mass and these four real
weak controls, every choice of the two imaginary swaps gives fewer
than twelve unit roots. At the displayed phases the $j=3$ Fourier
coefficient exceeds its necessary six-pair ceiling by a factor greater
than 8,620.17. The three Bernstein charts together cover the whole phase
plane in 71 examined boxes. [Unrestricted-phase certificate](faster_exclusion.json) ·
[Fourier bounds and checker](../algebra/quartic_ceiling.py)

## Larger gap and smaller complex-amplitude spread

**[Proved by interval computation.]** The original seven-state bond admits
ten simple eight-bit leading Fermi points at carrier mass **2.205962**.
The two fields on physical states L1 and R1 are respectively
$0.0001270807490226$ and $-0.0001443748135869$ in weak units.
The complex LL and RR swaps are $0.00006232752226248$ and
$-0.0001086787711819+5\times10^{-16}i$. All 55 unordered pair sums,
including doubles, are distinct. Their pair-product chord exceeds
$0.00506041408$. The smallest absolute velocity exceeds
$5.33242196\times10^{-16}$ in units of $\tau$ per unit of cell momentum.
The carrier gap exceeds $0.3038489$ in walk units. These are properties
of the leading one-particle symbol in the legal nine-site-cell sector.
The microscopic CFT and growth beyond five pairs remain open.
[Literal input](ordinary_short.json) · [Rounding checks](shortening_scan.json) ·
[Independent rational verification](../audit/short_rational.json)

The real control coordinates used by the search are
$(\mu,\eta,\operatorname{Re}\kappa_L,\operatorname{Re}\kappa_R)$.
The coefficients multiplying the L1 and R1 occupation projectors are
$\mu+\eta$ and $\mu$. The two swaps and the fields have a
largest-to-smallest magnitude ratio below 2.317. Resolving the nonzero
real Hermitian quadratures gives a ratio $2.88750\times10^{11}$.
The ratios describe the weak terms before including the physical port,
conversion and walks. This member keeps the original eleven off-diagonal
Hermitian transition supports. [Bond table](../../d7_larger_n_20261129/LITERAL_MEMBERS.md)

## Factoring the reciprocal determinant

For real fields and swaps the determinant is
$D(x)=F_0+2\sum_{q=1}^8 F_qT_q(x)$ with $x=\cos k$. The five
roots of $T_5$ occur when $F_0=F_1=0$, $F_2=F_8$, $F_3=F_7$ and
$F_4=F_6$. Then

$$
D(x)=2T_5(x)[F_5+2F_6T_1(x)+2F_7T_2(x)+2F_8T_3(x)].
$$

Slurm 17873132 on IAS Typhon searched ten logarithmic mass-gap panels
from 0.009 to 0.46 using an interpolated four-control determinant.
The single returned seed converged in four multiprecision Newton steps
on the physical $81\times81$ carrier grid. At the fitted
$a=2.205961751143492\ldots$, the remaining cubic has approximate roots
$-667876.57$, $-227257.77$ and $-19549.85$. None yields a sixth
reciprocal pair. The rounded long source with
$\operatorname{Im}\kappa_R=10^{-15}$ has ten simple crossings, all in band
four, as checked by two independent implementations. Fixing a shorter
mass, refitting four cosines and rounding the two literal fields and
both real swaps gives the short source above. [Pilot output](../data/d7a07-branches-2132/results/reciprocal8.json) ·
[Multiprecision refit](pilot_refit.json) · [Direct interval verification](../audit/ordinary_grid.json) ·
[Rational verification](../audit/ordinary_rational.json)

## Testing the residual quartic

To search other components, prescribe the four roots of $T_4$ by setting
$F_0=2F_8$, $F_1=F_7$, $F_2=F_6$ and $F_3=F_5$. Along every such
real branch $D=2T_4 Q$, where

$$
Q(x)=F_4+2F_5T_1(x)+2F_6T_2(x)+2F_7T_3(x)+2F_8T_4(x).
$$

The equation $Q(0)=F_4-2F_6+2F_8=0$ prescribes a fifth reciprocal
pair. To obtain two further distinct roots from $Q$ in $(-1,1)$,
Rolle's theorem and $|T'_j(x)|\le j^2$ require

$$
|F_5|\le4|F_6|+9|F_7|+16|F_8|.
$$

A separate continuation therefore brackets a zero of $F_5$ and checks
the remaining $Q$ intercept. It rebuilds the carrier at each mass and
balances each Newton equation by the degree-wise magnitude of its
coefficients. The derivatives include the derivatives of those row
scalings. Fixed-mass four-node fits and mass interpolants are numerical
search tools. [Continuation source](trace.py) · [IAS recipe](trace.job.json)

Slurm 17873208 tested 51 masses with gaps decreasing from 1.02 to
0.0038, with 3,864 seeded random control starts, six deterministic prior
directions at each mass and continuation from the preceding level.
The search recorded 738 reciprocal solutions across the 51 levels, including
678 successful transitions, and 11 closing brackets. All 11 brackets
refit at 384 bits on the physical carrier grid. Independent root
isolation at the exact printed decimal controls gives these counts.
[Raw mass trace](../data/d7a07-trace-2137/results/trace8.json) ·
[Physical endpoint checks](trace_checks.json)

| Closing condition | Refined masses | Number of points at each reciprocal endpoint | Residual obstruction on those branches |
|---|---:|---:|---|
| $Q(0)=0$ | 2.056968648 and 2.141742762 | 10 | The nearest additional $|\cos k|$ is approximately 50,507 and 70,846 respectively. |
| $F_5=0$ | Nine between 1.923502592 and 2.735531473 | 8 | In the numerical monomial-basis quartic $Q$, $|Q(0)|/\sum_{j=1}^4|[x^j]Q|>4.34\times10^9$ at every refit. |

The quartic's constant therefore remains far too large at the nine
sampled $F_5$ zeros. At each of the two $Q(0)$ closures a single RR
phase also gives ten simple, pair-separated crossings. Reshaping the
lower-mass solution produced the faster input above. Other real control
components, target cosines and closures between the sampled masses are
open. No six-pair input was found. [Center closures](trace_five.json) ·
[Fifth-harmonic closures](trace_stationary.json)

## Reproduction

Use Python 3 with NumPy, SciPy and python-flint 0.9. The remote search
uses NumPy, SciPy and a C99 compiler. From this directory the initial
branch search and shortened point can be reproduced with the commands
below. The finite input can also be verified directly by the separate
auditor. The pilot took 23 seconds on one Typhon CPU with 2 GB allocated
and exit status 0:0. The physical four-node continuation took 34 seconds
on one Typhon CPU with 2 GB allocated and exit status 0:0.
Independent auditor and author are distinct
OpenAI Codex GPT-6.2 Astra agents, each using max reasoning.

```sh
python refine.py ../data/d7a07-branches-2132/results/reciprocal8.json --output /tmp/d7a08-refit.json
python lift.py reciprocal.json --exponents 11 12 13 14 15 16 17 --factors 1 3 --output /tmp/d7a08-lifts.json
python shorten.py reciprocal.json --output /tmp/d7a08-shortening.json --best /tmp/d7a08-short.json
python ../../d7_seven_bit_retuning_20261203/certificate/certify.py ordinary_short.json
python refine.py ../data/d7a07-trace-2137/results/trace8.json --target t4-center --output /tmp/d7a08-c.json
python refine.py ../data/d7a07-trace-2137/results/trace8.json --target t4-f5 --output /tmp/d7a08-f5.json
python check_trace.py /tmp/d7a08-c.json /tmp/d7a08-f5.json --output /tmp/d7a08-trace-checks.json
python faster_lift.py /tmp/d7a08-c.json --output /tmp/d7a08-choices.json --best /tmp/d7a08-fast.json
python ../algebra/quartic_ceiling.py faster_short.json --phase-scale .01 --bits 1024 --limit 900 --output /tmp/d7a08-exclusion.json
```
