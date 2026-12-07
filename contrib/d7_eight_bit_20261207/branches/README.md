# Five reciprocal pairs at ordinary carrier gap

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
[Literal input](ordinary_short.json) · [Rounding checks](shortening_scan.json)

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

## Reproduction

Use Python 3 with NumPy, SciPy and python-flint 0.9. The remote search
uses NumPy, SciPy and a C99 compiler. From this directory the initial
branch search and shortened point can be reproduced with the commands
below. The finite input can also be verified directly by the separate
auditor. The pilot took 23 seconds on one Typhon CPU with 2 GB allocated
and exit status 0:0. Independent auditor and author are distinct
OpenAI Codex GPT-6.2 Astra agents, each using max reasoning.

```sh
python refine.py ../data/d7a07-branches-2132/results/reciprocal8.json --output /tmp/d7a08-refit.json
python lift.py reciprocal.json --exponents 11 12 13 14 15 16 17 --factors 1 3 --output /tmp/d7a08-lifts.json
python shorten.py reciprocal.json --output /tmp/d7a08-shortening.json --best /tmp/d7a08-short.json
python ../../d7_seven_bit_retuning_20261203/certificate/certify.py ordinary_short.json
```
