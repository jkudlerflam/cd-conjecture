# Retuning the original seven-state bond at seven bits

December 3, 2026. **Five leading modes are certified at seven bits. Six remain open.**
The original bond admits ten simple Fermi points at a seven-bit retuning, all
in the fifth of seven bands in increasing energy order. The ten points have
55 distinct unordered pair sums modulo $2\pi$, including the doubled momenta.
Directly reusing either of the two previously tested six-bit inputs gave zero
points. [Literal seven-bit input](witnesses/five_modes.json) ·
[Crossing and pair-sum certificate](witnesses/five_modes_certificate.json) ·
[Earlier transfer check](../d7_campaign_20261129/seven_bit_transfer.json)

## Physical member

Use the original one-site translation-invariant Hermitian nearest-neighbour
bond on $L_0,L_1,R_0,R_1,W,A,B$. There are seven bits and one head per
eight-site cell. The unbiased vacuum clock, equal carrier walks, opposite
ports, signed conversion, two exchange supports and zero illegal-pair penalty
are those of the original rule table. The weak controls below use
$\tau=\lambda^2g^2w_0^2$, where $w_j=(2/9)\sin^2((j+1)\pi/9)$.
All displayed inputs are exact decimals. [Microscopic bond table](../d7_larger_n_20261129/LITERAL_MEMBERS.md)

| Carrier mass $a$ | $\mu$ | $\eta$ | $\kappa_L$ | $\kappa_R$ |
|---:|---:|---:|---:|---:|
| 1.88619 | −0.3150136966 | 0.3703193093 | 0.02748936598 | −0.2000937834 + $3\times10^{-9}i$ |

The weak diagonal is $\mu+\eta p_i$ and the upper off-diagonal is
$\kappa_L\ell_i+\kappa_R r_i$, with
$p_i=\sum_{j>i}w_j$, $\ell_i=\sum_{j>i+1}w_j$, $r_i=\sum_{j\le i}w_j$.
The physical hopping $T$ comes from the pair resolvent of
$aI-\operatorname{Adj}(P_8)$. The seven-band symbol is
$H(k)=M+e^{ik}T+e^{-ik}T^t$, in units of $\tau$.

**[Proved by interval computation.]** Over the full Brillouin zone the
degree-fourteen Cayley polynomial has exactly ten simple real zeros. The
minimum chord between distinct pair products $e^{i(k_j+k_l)}$ exceeds
$0.00501150$ across all 1,485 comparisons. Five velocities have each sign,
and every $|dE/dk|$ exceeds $2.74294\times10^{-10}$ in units of $\tau$ per
unit cell momentum. At each root the inertia is four negative eigenvalues,
one zero and two positive. [Certificate](witnesses/five_modes_certificate.json) ·
[Ordered-band check](certificate/five_mode_member.json)

The five modes and all 55 distinct sums also survive independent simultaneous
perturbations of $3\times10^{-14}$ in each weak real quadrature, including
both imaginary swap components, and $10^{-20}$ in the mass. These sufficient
widths give a minimum pair-sum chord above 0.00261150 throughout the box.
[Stability certificate](certificate/five_mode_stability.json) ·
[Proof](certificate/README.md#how-much-perturbation-preserves-five-modes)

The microscopic sector comparison also applies. Choose $\nu=5/3$,
$g=\lambda=10^{-6}$ in walk units, $K=0$ and
$\Delta=a-2\cos(\pi/9)>0$. On rings of length divisible by eight, the
selection margin per wrong cell exceeds $0.00385920$. The leading velocities
are normalized by $\tau\simeq6.76\times10^{-28}$ for that choice. Infrared
matching to an interacting Virasoro central charge remains open.
[Selector evaluation](certificate/five_mode_member.json) ·
[Finite-port comparison theorem](../d7_campaign_20261129/NONZERO_PORT.md)

The physical weak field coefficients are $\mu+\eta$ and $\mu$.
Together with the two swap magnitudes their largest-to-smallest ratio is
about 11.46. Resolving the swaps into nonzero real Hermitian quadratures
raises this ratio to $1.05\times10^8$. The small RR quadrature matters
for pair-sum separation. The member uses the original eleven Hermitian
off-diagonal transition supports. A separate example with only three nonzero
weak controls has four modes, minimum speed above $1.13\times10^{-8}$
and pair-product chord above $0.01193$. [Three-control member](chiral/README.md)

## Reproduction

From this directory, run the following commands with Python 3 and
python-flint 0.9. The two primary point checks each take under a second on
the research workstation. They rebuild the hopping by solving the physical
$64\times64$ grid and isolate every real root with outward-rounded Arb
arithmetic. The characteristic polynomial at each isolated root supplies
the physical velocity and band index.

```sh
python certificate/certify.py witnesses/five_modes.json
python certificate/check_member.py witnesses/five_modes.json
python witnesses/rational_check.py witnesses/five_modes.json
```

The third command uses only Python's standard library. It obtains $T$ from
the rational path recurrence and bounds the clock probabilities through the
cubic equation for $2\cos(2\pi/9)$. It proves monotonicity or excludes zero
on subdivisions of the tangent and cotangent charts. This independently
recovers the ten simple points, both velocity signs and all 55 separated
pair sums. [Exact rational cross-check](witnesses/five_modes_rational_check.json)

## Searching for six

Six modes would require twelve simple Fermi points and 78 distinct pair sums.
There is a region around the tabled input in which even the twelve points
are impossible. The mass may vary by $\pm0.00005$. Each of
$\mu,\eta,\operatorname{Re}\kappa_L,\operatorname{Re}\kappa_R$ may vary
independently by $\pm0.0002$, and **both imaginary exchange components are
unrestricted**. The count stays below twelve throughout. The exclusion also
holds on the entire imaginary-swap plane at each of six other seven-bit
five-mode inputs and at both inherited six-bit real backgrounds. The
proof uses necessary inequalities on the Bloch determinant coefficients.
[Derivation and interval proof](certificate/HARMONIC_EXCLUSION.md) ·
[Box certificate](certificate/five_mode_phase_box.json)

At carrier mass 2, if both exchanges are purely imaginary, arbitrary
values of both physical fields and both swap amplitudes give at most
ten unit roots, counting multiplicity. The computer-assisted proof
covers all four unbounded controls, including their limits at infinity.
A six-mode member at this mass would require a nonzero real part on
at least one exchange. [Mass-two proof](chiral/README.md#varying-both-data-fields) ·
[Four-parameter coverage](chiral/mass2_fields.json)

We fitted five reciprocal pairs by varying the mass and the four real
controls, then added a physical imaginary swap to split the opposite-momentum
pair sums. A separate continuation varied all five prescribed root cosines
336 times across seven starting solutions. The closest remaining candidate
root had $|\cos k|>21{,}122$ in those numerical refits. A separate search
with free mass and both complex swaps found 24 solutions of seven harmonic
equations. Direct interval checks counted at most eight crossings at each
resulting decimal input. The tests leave other components of the physical
parameter space open. The five-mode result extends the
certified finite example to an eight-site cell. Growth with cell size
and a microscopic unbounded-$c$ theorem at $d=7$ remain open.
[Search data and reproduction](harmonics/README.md) ·
[Continuation audit](inverse/README.md)

OpenAI Codex (GPT-6) produced the search and exposition with separate
agents for continuation, the imaginary-swap sector and certification.
The certificate derives the physical matrices independently of the
floating search. Independent human review is outstanding.
