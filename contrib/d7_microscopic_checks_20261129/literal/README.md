# Physical projection of the seven-state four-flavour seed

November 29, 2026. **[Numerical literal matching and proved finite one-body bounds.]** The full 256-state payload space of two four-bit cells gives the quadratic hopping used in both four-flavour candidates. Their exact mass-two hopping and six physical controls give eight simple zero-energy crossings in cell momentum. A conservative interval of nonzero conversion amplitudes preserves their eight crossings in the one-body coefficient of the two-port expansion. The physical chain at finite port also generates interactions and higher port orders. No microscopic Virasoro central charge is inferred.

## Microscopic input and energy unit

The site basis is `L0,L1,R0,R1,W,A,B` with charges `0,2,0,2,0,-1,+1`. The real walk unit is one. The oriented operator coefficients below multiply the indicated transitions, with the Hermitian conjugate added on every nearest-neighbour bond.

| Input | Output | Coefficient |
|---|---|---|
| `W R_a` | `L_a W` | −1 |
| `A R_a` | `L_a A` | −(−1)^a |
| `B R_a` | `L_a B` | −1 |
| `W W` | `B A`, `A B` | +λ, −λ respectively |
| `A R1` | `B R0` | g |
| `L0 L1`, `R0 R1` | `L1 L0`, `R1 R0` | τκL, τκR respectively |

There are eleven off-diagonal supports, or 22 directed matrix units. The onsite term costs ν per head and Δ above W for each active carrier. The bit fields are τ(μ+η) on L1 and τμ on R1. A nonnegative penalty K per LR pair vanishes in the frozen sector. All terms have one-site translation invariant physical coefficients. The calculations use invariant equal cells of length n+1, an isolated interface and the common shift ν removed. A compatible-ring selector also requires a choice of ν, λ and the physical weak coefficients satisfying its inequalities. [Ground-sector assumptions](../../d7_campaign_20261129/NONZERO_PORT.md)

The vacuum cell embeds payload $b$ as $\sum_j v_j|L_{b_0}\cdots L_{b_{j-1}} W R_{b_j}\cdots R_{b_{n-1}}\rangle$, with $v_j=\sqrt{2/(n+2)}\sin[(j+1)\pi/(n+2)]$. The mass is $\Delta+2\cos(\pi/(n+2))$, and the weak energy unit is $\tau=\lambda^2g^2v_0^4$. The source across two cells has endpoint amplitude $v_n v_0$. All reported slopes differentiate actual eigenvalues with respect to cell momentum. The Bloch momentum conjugate to physical site count is smaller by n+1 within a single translated tiling.

## Direct reductions

The script reads explicit physical word pairs and changes adjacent letters with the bond table. In payload number q the WW code has physical charge 2q. The charged basis enumerates two carrier heads, clock positions and bit string with the same charge. Including AA and BB allows conversion to change the number of bits at fixed charge. The charged dimension in this sector is

    (n+1)^2 [C(2n,q+1) + 2 C(2n,q) + C(2n,q-1)].

All q=0,…,2n exhaust the WW code. Active-head pairs with total charge outside this range have zero source. At n=4 the calculation includes 25,550 active-pair words and 6,400 WW words. Keeping q=0,1 gives the exact vacuum-normal-ordered one-body part with polynomially many charged words. Full Fock matching also checks every higher occupation. The direct word action has zero leakage in these blocks.

Write A=Hactive(0)−EWW, C for the conversion in walk units and S=V G for the physical port source from the orthonormal two-cell code. In the active word basis, A consists of the two literal walks plus twice the common mass on the diagonal. With R=A⁻¹ the λ²g² coefficient is −(C R S)†R(C R S). The λ²g⁴ coefficient is −(C R C R S)†R(C R C R S). We extract their scalars and one-particle matrices from q=0,1, construct the fermionic parity strings explicitly, and compare on every Fock state. For the quartic we also extract its normal-ordered two-particle matrix and lift it back onto all occupations.

| IAS calculation | n=3 | n=4 |
|---|---:|---:|
| Two-cell code states | 64 | 256 |
| Maximum K2 quadratic reconstruction error in raw coefficient units | 1.09×10⁻¹⁸ | 2.17×10⁻¹⁹ |
| Maximum K4 quadratic-plus-quartic reconstruction error, raw | 2.82×10⁻¹⁸ | 3.04×10⁻¹⁸ |
| K4 nonquadratic spectral norm across all occupations, divided by alpha4 | 0.09267489162 | 0.16990660341 |
| K4 two-particle quartic spectral norm, divided by alpha4 | 0.06412165730 | 0.10855041822 |

The historical n=3 normalized T and raw quartic matrix agree to 3.47×10⁻¹⁸ and 6.51×10⁻¹⁹ respectively. The new n=3 true minimum slope is 1.21266516×10⁻⁶ τ, with minimum of the 21 pair chords 0.03420263. The source uses the actual six background controls with the optional WR1 term absent. [Validated pilot output](../data/literal/literal_projection.json) · [Four-bit quartic](../data/four/n4_order4.json)

## Four-bit source and precision

For n=4 the squared vacuum profile is $(1,3,4,3,1)/12$, so $v_0^4=1/144$. Direct projection gives $p=(11,8,4,1)/12$, $\ell=(8,4,1)/12$ and $r=(1,4,8)/12$. For $M_{ii}=\mu+\eta p_i$ and $M_{i,i+1}=\kappa_L\ell_i+\kappa_R r_i$, the generated tridiagonal matrix obeys

    M12 = (4/9)(M01+M23),  M00+M33 = M11+M22,  M00−M33 = (5/2)(M11−M22).

The hopping indices are zero based. The intercell hopping has its row in the left cell and its column in the right. All sixteen entries of the literal coefficient, after division by $v_0^4$, agree with the rational independent Green recurrence to 1.91×10⁻¹⁷. The measured combined generated onsite correction is at most 4.88×10⁻¹⁹ τ. The comparison uses its Hermitian part. The residual antisymmetry is below 9.76×10⁻¹⁹ τ. All six individual background lifts agree across Fock space to at most 4.45×10⁻¹⁶. [Independent rational coefficients](../auditor/green.json)

For each exact supplied decimal tuple we form the integer determinant $P(t)=\det[D(1+t^2)h(2\arctan t)]$, with $h=M+T e^{ik}+T^\dagger e^{-ik}$ and $D$ a positive common denominator. Eight exact disjoint sign changes exhaust its degree. If $J(t)$ is the sum of all order-three principal minors of that scaled matrix, the physical eigenvalue slope at a zero is $P'(t)/(2D J(t))$. This follows by differentiating the determinant in momentum and in a scalar spectral shift. Rational interval evaluation bounds the slope at each enclosed zero. Pair products of the unit-circle roots are enclosed by rational discs. We repeat the certificate with the binary64 literal coefficients interpreted as their exact binary rationals. Direct Hermitian eigensolves on an 8192-point mesh provide another check of each crossing and its band index.

| Exact physical source | Exact min slope in τ, approximate | Exact pair-chord lower bound | Max angular shift using measured coefficients |
|---|---:|---:|---:|
| First mass-two tuple | 7.16444456×10⁻¹¹ | 0.019112801093 | 1.45×10⁻⁷ |
| Second mass-two tuple | 8.44193692×10⁻¹¹ | 0.002379113294 | 3.22×10⁻⁷ |

All eight crossings are in the same ordered band for each tuple. The maximum first-tuple variation in the full symbol due to measured T and profiles is 7.28×10⁻¹⁷ τ. Conventional binary64 eigenvalue root finding on the exact-coefficient input adds an angular difference up to 2.86×10⁻⁷. Precision in momenta reflects the extremely small physical velocities. The normalized K4 nonquadratic interaction divided by the first leading slope is 0.002372 at g=10⁻⁶. This ratio concerns the local two-cell term and uses cell length one in momentum. [First literal and exact comparison](candidate4_initial_check.json) · [Second comparison](candidate4_second_check.json)

## Sufficient nonzero conversion interval

Both physical tuples have exactly eight simple crossings and all 36 distinct unordered pair sums in the one-body part at order λ² for all $0<|g|\le10^{-8}$, even when the six weak physical controls vary independently by 10⁻¹⁵ in τ units. For these intervals the pair chords exceed 0.015109045678 and 0.000378034236 respectively. At port order two, both ports must use the same cell interface to remove all active heads. The one-body symbol therefore has degree at most eight after the half-angle substitution for every such g.

With $Y=A^{-1/2}S/v_0^2$ and $B=A^{-1/2}CA^{-1/2}$, the port energy divided by $\lambda^2v_0^4$ is $-Y^\dagger(I+gB)^{-1}Y$ at second port order. At zero conversion AB and BA are orthogonal path copies related to a scalar grid by the A prefix parity. Thus $Y^\dagger Y=(31067/51480)I$ from the exact endpoint Green value. Each cell conversion is a matching of norm one, and the gap of A is $2(2-\sqrt3)$. Consequently $\|B\|^2\le(2+\sqrt3)^2<14$. Parity $(-1)^{N_A}$ anticommutes with C, commutes with A and has a definite value on S. All odd moments vanish. After the g⁰ scalar and g² leading term, the remaining local operator in τ units is negative semidefinite, with its magnitude at most

    c = (31067/51480) * 14² g² / (1−14 g²).

Its eigenvalues on q=1 and its scalar on q=0 lie in [−c,0], so centering the former by the latter has norm at most c. The periodic Bloch symbol compresses that two-cell matrix by the column $(I,e^{ik} I)^T$, of squared norm two. Its error is bounded by $2c=(1522283/6435)g^2/(1-14g^2)$. The six-control error has row norm below $5\epsilon$ for coordinatewise variation ε, since the two incident off-diagonal changes each have magnitude at most √2 ε and the diagonal change at most 2ε.

At exact rational bracket endpoints, an upper bound for the infinity norm of the inverse follows from its adjugate, using |Re|+|Im| on each numerator entry. Taking the reciprocal lower bounds the smallest absolute eigenvalue. The endpoint gaps exceed 5.5199×10⁻¹⁴ τ and 3.0293×10⁻¹⁴ τ, respectively. Even at the largest allowed g, $2c+5\epsilon<2.866\times10^{-14}$. Each endpoint retains its determinant sign by Hermitian inertia. Eight disjoint sign changes again exhaust the degree, and the rational discs for the entire brackets give the stated chord margins. [First exact budget](candidate4_initial_conversion_budget.json) · [Second exact budget](candidate4_second_conversion_budget.json) · [Sharper finite-g rational calculations](../finite/rational_results.json)

## Full Fock calculation with finite conversion

For the first mass-two tuple we sum the conversion exactly at port order two on all 256 code states. Write $\widehat S=S/v_0^2$ and $X=CRCR\widehat S$. After subtracting the scalar and the Gaussian leading part, the correction in τ units is exactly $-g^2X^\dagger(A+gC)^{-1}X$. The finite inverse uses all charge-compatible AA, AB, BA and BB words. The physical weak backgrounds enter the code directly at this port order. Inserting one within the charged inverse introduces another factor of λ².

With $Z=CRX$ the identity $-X^\dagger(A+gC)^{-1}X=-X^\dagger R X-g^2Z^\dagger(A+gC)^{-1}Z$ separates the measured K4 part from all higher conversion orders. After normal ordering the last term we can resolve operators with six or more fermion factors without cancellation against larger terms. Each norm in the table is the maximum spectral norm over all exact payload-charge blocks of the single interface.

| g | One-body crossings | Minimum physical slope in τ | Min pair chord | Nonquadratic norm in τ | Beyond-quartic norm in τ |
|---:|---:|---:|---:|---:|---:|
| 10⁻⁶ | 8 | 7.16365×10⁻¹¹ | 0.01909549 | 1.6990660×10⁻¹³ | 1.1113039×10⁻²⁶ |
| 10⁻⁵ | 8 | 7.07130×10⁻¹¹ | 0.01526441 | 1.6990660×10⁻¹¹ | 1.1113039×10⁻²² |
| 10⁻⁴ | 0 | — | — | 1.6990661×10⁻⁹ | 1.1113041×10⁻¹⁸ |
| 10⁻³ | 0 | — | — | 1.6990748×10⁻⁷ | 1.1113191×10⁻¹⁴ |

At the two root-bearing g values the local nonquadratic norm divided by the contemporaneous minimum slope is 0.00237179 and 0.24027649. There is no volume factor or RG analysis in these ratios. All four sampled crossing counts agree with the independent rational one-body certificate. The maximum difference of corresponding root angles is 1.93×10⁻⁷ radians. The shifted relative linear solve residual is below 3.54×10⁻¹⁵. The normalized resolvent identity discrepancy is below 1.12×10⁻¹⁶. Typhon job 17809535 completed in four seconds, with zero exit code. [Physical full Fock calculation](../data/four_full/full_conversion.json) · [Slurm accounting](../data/four_full/accounting.psv) · [Exact one-body checks](../finite/rational_results.json)

## Five bits with the same physical alphabet

For Team A's separate mass-two five-bit tuple, the q=0,1 calculation includes all 11 vacuum and one-particle payloads, 2,808 active words and the actual six physical weak couplings. The 25 normalized hopping entries match the independent rational coefficients within 7.58×10⁻¹⁸. All eight crossings have the same ordered band index and slope signs as the independent certificate. The crossing momenta differ by at most 3.04×10⁻⁸ radians, with minimum absolute slope 7.33195055×10⁻¹⁰ τ and minimum pair chord 0.0100693683. The remaining polynomial degree two is nonreal. The larger cell realizes four leading pairs again. Its other 1,013 payload occupations are outside this one-body check. The maximum relative solve residual is 2.14×10⁻¹⁶. [Direct comparison](n5_eight_comparison.json) · [Physical IAS output](../data/exact/n5_eight.json) · [Peer algebraic certificate](../../d7_larger_n_20261129/audit/certificate_n5_eight.json)

## Reciprocal six-bit seed and Cooper transfers

The separate six-bit tuple has mass 2.036580773717873, real swap coefficients and ten certified crossings forming five time-reversed pairs. Their total cell momenta all vanish. We use the exact physical charges 0, 2 and 4 to extract the 12-orbital one-body matrix and the complete normal-ordered two-particle quartic W at fourth conversion order. These charges contain 79 of the 4,096 code occupations. The spectral norm of the 66×66 two-particle coefficient, in units $g^2\tau$, is 0.09185842408. The largest active charge block has 17,836 physical words and 66 code sources. The largest relative solve residual is 1.58×10⁻¹⁵. [Physical IAS output](../data/cooper/n6_reciprocal.json) · [Physical source and exact band certificate](../../d7_larger_n_20261129/audit/certificate_n6_pilot.json)

At each independently certified positive root we form the one-body spectral projector $P=uu^\dagger$ by the adjugate of $h-EI$ divided by its trace at the eigenvalue $E$ nearest zero. The eigenvalue uses Newton iteration at 45 and 80 decimal digits. Channels are ordered by increasing positive momentum $k$. We choose pair creation order $(+k,-k)$ and $u(-k)=\overline{u(k)}$. A normalized single-cell eigenvector has amplitudes $(u,e^{ik}u)$ over the two cells of the interface. For a cell index $s_i\in\{0,1\}$ and bit index $a_i$, the antisymmetric two-particle coefficient for $i<j$ is $i\beta_{ij}$ with

$$
\beta_{ij}=2\,\mathrm{Im}\!\left[e^{ik(s_i-s_j)} P_{a_i a_j}\right].
$$

The time-reversed wedge is invariant under the remaining phase choice of $u(+k)$. In the normalized matrix-unit basis the bare pair transfer is $\beta_i^T W\beta_j$. The following table gives the signed result in units of $10^{-5}g^2\tau$, without velocity or volume factors.

| Positive $k$ | 0.35785 | 0.89689 | 1.62047 | 2.14646 | 2.88263 |
|---:|---:|---:|---:|---:|---:|
| 0.35785 | 2.42882 | 5.39247 | 6.82380 | 5.69024 | 1.72678 |
| 0.89689 | 5.39247 | 11.98644 | 15.20581 | 12.70262 | 3.86061 |
| 1.62047 | 6.82380 | 15.20581 | 19.39124 | 16.26002 | 4.95739 |
| 2.14646 | 5.69024 | 12.70262 | 16.26002 | 13.67090 | 4.17731 |
| 2.88263 | 1.72678 | 3.86061 | 4.95739 | 4.17731 | 1.27880 |

All ten off-diagonal entries are positive in this convention. The maximum slope difference between the measured and certified source matrices at the certified root momenta is $5.52\times 10^{-20}\tau$. Their intercell and onsite coefficient discrepancies reach $1.07\times10^{-17}\tau$ and $2.98\times10^{-17}\tau$. The binary64 source matrix evaluated in high precision has energy offsets near $-2.58\times10^{-17}\tau$ at these momenta. This matters because the minimum certified absolute slope is $1.81\times10^{-16}\tau$. The pilot therefore omitted a binary64 root count. Changing the eigenprojectors from certified-input to literal-input moves the displayed Cooper entries by at most $2.72\times10^{-20}$ in $g^2\tau$ units. The 45- and 80-digit calculations agree at the stored precision. This comparison concerns the bare transfer matrix. An interacting five-channel RG flow and a microscopic central-charge determination require additional information. [Projector computation and precision records](n6_cooper.json) · [Projector algorithm](n6_cooper.py)

## Reproduction and incoming candidates

Python 3.10+, NumPy and SciPy suffice. The [baseline recipe](../literal.job.json) and [fourth-order recipe](../n4-order4.job.json) run the many-body physical computation on Typhon. The former took 0.11 and 0.42 seconds of Python wall time at n=3 and n=4, the later full fourth-order n=4 run took 0.58 seconds. The worker was OpenAI Codex `/root/d7_literal`, launched as GPT-6.2 Astra with max reasoning. The independent team auditor supplied a separately constructed rational Green recurrence and a real Pfaffian root audit. No independent human review is claimed. [Team run register](../RUNS.md) · [Independent Pfaffian audit](../auditor/n4_pfaffian.json)

For a new n≥4 candidate use a record like [the input table](n4_order4_cases.json). Set the actual mass, μ, η and the real/imaginary parts of both swaps. Optional `walk_phases_rad` multiplies each A and B directed walk by exp(iφ), indexed by its physical bit. `port` specifies two directed complex source amplitudes in real/imaginary pairs and `conversion_phase_rad` changes the AR1→BR0 phase. These are physical modifications. The mass-two certificates above use the unmodified signed walks, antisymmetric port and real conversion. Use `"charges":[0,1]` for a one-body precheck and `"charges":"full"` for every Fock state. The sampled band readout tests the supplied symbol. An exact certificate needs its own coefficient arithmetic.

```sh
cd contrib/d7_microscopic_checks_20261129
python literal/candidate_check.py ../d7_larger_n_20261129/candidate4_initial.json \
  data/literal/literal_projection.json auditor/green.json --output /tmp/d7-initial-check.json
python literal/conversion_budget.py ../d7_larger_n_20261129/candidate4_initial.json \
  auditor/green.json /tmp/d7-initial-check.json --output /tmp/d7-initial-budget.json
```

The alternate input is `../d7_larger_n_20261129/audit/input_n4_second.json`. The two exact checks take under one second each. Exact certificates concern the specified finite, normalized one-body operators. Establishing a microscopic central charge requires uniform many-cell and interacting infrared control.
