# Finite conversion at the two-port-insertion coefficient

Both physical inputs have seven on-site letters, nearest-neighbour walks, the signed `WW -> BA-AB` port, one `A R1 <-> B R0` conversion and six real field/swap controls. The weak physical fields and swaps scale as `t0=lambda^2 v0^4 g^2`. We hold their dimensionless coefficients fixed throughout each sweep. We use cell momentum; site-coordinate group velocity multiplies a reported slope by `(n+1)t0`. The `n=4` controls are the exact decimals from [the first algebraic-search candidate](../../d7_larger_n_20261129/candidate4_initial.json). The `n=3` controls come from [the published seed](../../unbounded_smaller_d_20261128/candidate_checks/exact_seed7_n3.json).

## Local coefficient and units

In the all-W orthonormal clock code, the port can return the system to the code after two insertions only at the same boundary on a ring with at least three cells. The intermediate pair has carrier gap matrix `A = H_pair(g=0) - E_WW` and unit conversion matrix `C`. Its unit endpoint source `S` inserts BA with sign + and AB with sign − at clock positions `(n,0)`. The orthonormal physical source is `v0^2 S`. With `R=A^-1` and `R_g=(A+g C)^-1`, the observable in units `t0` is

```
B(g) = [-S* R_g S + S* R S]/g²
     = -Y* R Y - g² Z* R Z - g⁴ U* R_g U
Y=C R S,   Z=C R Y,   U=C R Z.
```

The subtracted term is a scalar on all payloads. The resolvent identity iterates in even powers because `A` preserves and `C` flips the parity of the number of A heads. `S` starts in a single parity. The expression is exact for the coefficient of `lambda²` at each stated `g`. The physical backgrounds contribute their first-order code projection at this same order. Their action in intermediate sectors, additional port insertions, and their effect on selection require higher orders in `lambda`.

Vacuum normal ordering gives `h_ij = <i|B|j> - delta_ij <vac|B|vac>`, with the left-cell modes followed by the right-cell modes. The finite-g one-body symbol is `M+J(k)*hJ(k)`, `J(k)=(I,exp(ik) I)^T`. Its Fermi points need not coincide with the Fermi points of the interacting problem. The complete two-cell residual discards the scalar and the Fock-space lift of `h`. We quote its spectral norm.

## Three-flavour local full-Fock comparison

The [IAS run](../data/conversion/finite_conversion.json) used all 64 payload states and a 4096-dimensional two-carrier inverse. Its largest finite-g Frobenius solve residual was `2.85e-15`. Every converted-kernel identity agreed in an independent shifted solve. The independent [50-digit cell-product audit](../data/spectral/spectral_audit.json) reproduced the nonquadratic norms at `g=.001,.01` within `3.9e-17` and the angles within `1.5e-11` rad. IAS job 17809524 completed with exit 0:0 in one second on one CPU with a 2 GB request. [Accounting](../data/conversion/accounting.psv)

| Physical conversion g | One-body roots | Least pair-sum chord | Largest angle shift from g=0, rad | Full nonquadratic norm / leading minimum slope |
|---:|---:|---:|---:|---:|
| .0001 | 6 | .0340138 | .0000579550 | .000764225 |
| .001 | 6 | .0152816 | .00580918 | .0764227 |
| .003 | 6 | .0298066 | .0534705 | .687822 |
| .01 | 4 | .0148974 | | 7.64462 |
| .03 | 2 | .727775 | | 68.9724 |
| .1 | 2 | .899396 | | 788.526 |

The denominator is the smallest leading physical eigenvalue slope, `1.21266516e-6` in `t0` per unit of cell momentum. Pair chords are dimensionless. The last column compares two coefficients expressed in the same cell units. The angle shifts in the preceding column come directly from root calculations. The local limit of the nonquadratic norm divided by `g²` is `0.0926748916186832`.

## Four flavours and an all-orders-in-g root count

[rational_conversion.py](rational_conversion.py) independently builds exact zero- and one-payload kernels from each legal pair-head word. A local parity gauge makes the mass-two walk a copy of the rational square-grid inverse in each fixed head/payload block. The integer kernels include both port channels and all intermediate payload changes compatible with the charge. The calculated leading hopping matches the endpoint Gram expression entry by entry. The rational one-cell projections use the actual physical `n=4` weights `(1,3,4,3,1)/12`.

Let `X_j=(CR)^j S`. The rational truncation through `j=s` of `B(g)` has terms `-g^(2j-2) X_j* R X_j`. Its exact remainder is `-g^(2s) X_(s+1)* R_g X_(s+1)`. For `A >= b I`, `||C|| <= 2` and `||S||=sqrt(2)`, the remainder lies between `-e I` and zero, where

```
e = 2 |g|^(2s) (2/b)^(2s+2)/(b-2|g|).
```

We use `b=3/4` at `n=3` and `b=1/2` at `n=4`, both strictly below `2[2-2cos(pi/(n+2))]`. Subtracting the vacuum scalar leaves the one-body tail between `-eI` and `eI`, so its Bloch norm is at most `2e`. These bounds include the entire finite-g inverse.

Put `q=tan(k/2)`, and let `D(q)` be the polynomial matrix `(1+q²)M_total + (1+iq)^2 T + (1-iq)^2 T*`. For complex `|q|=1`, its perturbation has norm at most `12e`, since the onsite error is at most `2e` and each hopping error is at most `e`. A rational bound `b_D` comes from sums of absolute row/column norms of the three truncated coefficient matrices. Expanding the determinant by columns and using Hadamard's inequality bounds the change on the unit circle by `(b_D+12e)^n-b_D^n`. Cauchy's formula gives the same absolute enclosure for every real coefficient of `det D(q)`.

For each proposed interval `(a,b)`, an integer Möbius transform maps positive parameters to this interval. Interval arithmetic fixes the signs of the transformed coefficients for the **true** determinant. Zero sign variations exclude real roots, one variation gives exactly one root counting multiplicity. The test covers both unbounded tails and separately checks the leading coefficient for `k=pi`. The interval endpoints have strict signs. Products of rational midpoint phases, with rigorous radii `|z(q)-z(q_mid)| <= b-a`, bound the minimum chord over all unordered pairs, including repeated indices.

| n=4 conversion g | Certified simple roots | Certified pair chord, rounded down | Largest angle shift of rational truncation, rad |
|---:|---:|---:|---:|
| 0, normalized limit | 8 | .01910479 | 0 |
| .000001 | 8 | .01908753 | .00013713 |
| .000003 | 8 | .01894897 | .00123468 |
| .00001 | 8 | .01525630 | .01379651 |
| .00003 | 8 | .00731155 | .14004662 |
| .0001, .0003, .001 | 0 at each | | |

The least truncated slope at `g=.00001` is `7.07129593e-11` in `t0` per cell momentum, with physical `t0=lambda² g²/144`. The uniform Bloch tail bound for this row is `2.15e-51` in those units. At `n=3` this certificate gives six simple roots at `g=.0001,.001,.003` and four at `.01`. The full intervals, signed derivative diagnostics, determinant error budgets, and independent source digests are in [rational_results.json](rational_results.json).

The independent [50-digit single-cell spectral sum](../data/four_spectral/n4_spectral.json) found 8, 8 and 0 roots at `g=1e-6,1e-5,1e-4`. The angles of its eight-root sets agree with the rational truncation within `4.5e-16` rad. Dividing the [full-Fock fourth-order reconstruction](../data/four/n4_order4.json) by the squared endpoint probability gives `||K4_nonquad||=0.169906603411299`. Its contribution `g² ||K4_nonquad||` is about 0.00237, 0.237 and 2.13 times the leading minimum slope at `g=1e-6,1e-5,3e-5`, respectively. The finite-g one-body crossings above include all conversion orders.

## Common field shift at g = 0.0001

Increasing the common data field by `delta mu=g²/100=1e-10` in `t0` units restores **eight simple roots** at `n=4,g=.0001`. This increases the physical L1 and R1 coefficients by `t0*1e-10`; all other parameters agree exactly with the original candidate. At the original value of the field there are zero roots. All 36 unordered pair products are distinct at the retuned point, with minimum chord strictly greater than `.0065008177758`. The vacuum-normal-ordered local nonquadratic coefficient is invariant under this field shift at order `lambda²`. Its numerical spectral norm `1.69906612177e-9 t0` is about **23.1644** times the retuned slowest slope in cell units. This is a finite one-body rescue in the presence of a sizeable two-cell residual. [Physical input](../retuned_n4.json) · [Exact verification](retune.py) · [Root and velocity certificates](retuned_n4_result.json)

The slowest absolute slope lies in `[7.3348242941572e-11, 7.3348242943054e-11]` in `t0` per unit of cell momentum. At a simple zero of `P(q)=det D(q)`, the physical derivative is `P'(q)/(2 tr adj D(q))`. The projected matrices use the orthonormal physical code. For the retuned result we enclose the true determinant coefficients and all principal minors, then evaluate the derivative ratio using rational intervals separately at each of the eight true roots.

The independent 50-digit single-cell product calculation gives the minimum chord `.00650881757469` and the slowest slope `7.334824294231311e-11`. Its root angles agree with the rational truncation within `4.5e-16` rad. [Independent solver](../auditor/n4_spectral.py) · [Run accounting](../RUNS.md)

## Tuned four-point resonances between successful sampled couplings

The roots are numbered from zero in increasing `k` in `(-pi,pi)`. A relative pair product `z_i z_j/(z_k z_l)` equals one at some `g` strictly inside each bracket below. All participating indices are distinct; both pairs contain a left and a right mover at the displayed nominal solutions.

| n | Pairs | Lower g | Upper g | Smallest fixed-box endpoint gap, lower bound | Uniform Bloch variation, upper bound |
|---:|---|---:|---:|---:|---:|
| 3 | (2,5) and (3,4) | .002577738 | .002577740 | 1.06662e-9 | 2.87943e-12 |
| 4 | (1,6) and (3,4) | .000027353264 | .000027353266 | 9.54829e-15 | 5.46512e-17 |

[quartet_collision.py](quartet_collision.py) proves that the same disjoint boxes each contain a simple root for every real `g` in the indicated interval. The least absolute eigenvalue of the truncated matrix at each box endpoint is bounded below by `|det H|/||adj H||_infinity`, using exact rational complex arithmetic. The upper perturbation bound includes the polynomial change in the local one-body coefficients and the signed all-orders remainder. Each determinant endpoint therefore keeps its sign as `g` varies. The `2n` sign changes exhaust the degree and the ordered roots vary continuously. With narrower certified boxes at the two stated `g` endpoints the imaginary parts of the relative pair products have strictly opposite signs. A uniform positive real part excludes a crossing at phase minus one, hence the intermediate value theorem gives an actual momentum-sum collision. [Endpoint signs and quantitative bounds](quartet_collisions.json)

The corresponding **actual local quartic matrix element is nonzero** everywhere in each listed bracket, including at the momentum collision. In `t0` units the following rigorous enclosures apply to the bare coefficient in vacuum normal ordering.

| n and scattering indices | Lower bound on absolute vertex | Upper bound |
|---|---:|---:|
| 3, (2,5) ← (3,4) | 2.495498729648e-8 | 3.660258142249e-8 |
| 4, (1,6) ← (3,4) | 8.9074417e-13 | 1.6922023e-12 |

For each of the four normalized zero modes `u_i`, let `w_i=(u_i,exp(ik_i)u_i)`. The vertex per cell is `(w_i wedge w_j)* W (w_k wedge w_l)` in the canonical ordered two-particle basis. The folded, vacuum-normal-ordered two-body kernel `W` is obtained by subtracting the vacuum scalar and the canonical lift of the one-particle part from the complete two-payload block. We compute its terms through `K6` in exact rational arithmetic. For the omitted negative semidefinite kernel, subtracting the vacuum scalar costs at most `e` and its one-body lift on the two-payload sector at most `2e`, so the omitted quartic norm is at most `3e`. The rational `K4` entries agree with the independent literal full-Fock matrices to `5.7e-17` or better in normalized units.

The spinor comparison uses exact inertia to put a single reference eigenvalue inside `(-sigma,sigma)`, with `sigma=.01` at three flavours and `.04` at four. Finite-`g` kernel variation and motion within the fixed root box perturb the reference matrix by at most `delta`. At its true zero eigenvalue the remaining eigenvalues have absolute value at least `sigma-delta`. Dividing the residual of a rational reference spinor by this gap encloses its angle to the true kernel up to its arbitrary phase. The spectral norm estimates on the two antisymmetric products and on `W` then give the intervals above. These are matrix elements of the actual finite-`g`, order-`lambda²` local operator at the quadratic Fermi states. The momentum and coefficient following finite-density normal ordering and further RG steps remain open. [Proof implementation](quartet_vertex.py) · [Amplitudes and error budgets](quartet_vertices.json)

The independent auditor repeated the four endpoint phase checks with Pfaffians, and projected the literal two-cell `K4` kernel using eigenprojector traces. At the midpoint values of `g` this gives `|Gamma4|=.004631962874485757` and `.0017261044143343093` for three and four flavours, before multiplying by `g²`. The auditor also reviewed the finite-g tail and eigenvector-angle estimates. [Independent audit](../auditor/quartet_check.py)

## Reciprocal six-payload point and five Cooper channels

The reciprocal `n=6` input has ten simple leading roots on a ring of cells with seven microscopic sites per cell. The five positive cell momenta are approximately 0.35785217, 0.89688571, 1.62046752, 2.14645973 and 2.88262784. Each forms a momentum-zero pair with its negative. **All ten transfers between distinct pairs have a strictly positive leading matrix element** in the time-reversal convention below. The lower bound on the smallest is `1.72677846593e-5`; the upper bound on the largest is `1.62600165436e-4`. The matrix entries multiply `g² t0 = lambda² g⁴ v0⁴`, where `v0⁴=(2-sqrt(2))²/256`. [Exact input](../../d7_larger_n_20261129/audit/input_n6_pilot.json) · [Ten-root certificate](../../d7_larger_n_20261129/audit/certificate_n6_pilot.json) · [Signed transfer intervals](../data/cooper_bounds/cooper_n6_interval.json)

Channels below are in increasing positive momentum. For readability the table is in units of `10^-5 g² t0`.

| From / to | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|
| 1 | 2.428824 | 5.392471 | 6.823799 | 5.690241 | 1.726778 |
| 2 | 5.392471 | 11.986437 | 15.205805 | 12.702618 | 3.860613 |
| 3 | 6.823799 | 15.205805 | 19.391242 | 16.260017 | 4.957386 |
| 4 | 5.690241 | 12.702618 | 16.260017 | 13.670896 | 4.177313 |
| 5 | 1.726778 | 3.860613 | 4.957386 | 4.177313 | 1.278797 |

Each ordered pair is created as `c†(+k)c†(-k)`, with `u(-k)=conj u(+k)` in the orthonormal physical-code metric. The two-cell wave is `J=(u,exp(ik)u)`. Its pair vector has component `(J wedge conj J)_ab=2i Im(J_a conj J_b)` for `a<b`; the arbitrary phase of the positive-momentum spinor cancels. The table is the per-cell coefficient of the ordered Fourier-space matrix element with the usual momentum-conserving volume factor removed. Converting from this ordering to right-then-left movers requires reversing each pair whose positive-`k` slope is negative, multiplying its corresponding row and column by minus one. The signed entries alone do not determine the eigenvalue signs or an interacting RG flow.

The interval calculation reconstructs the complete zero-, one- and two-payload sectors that determine the normal-ordered two-body matrix. They contain 79 code states, `1+12+66`; the full two-cell code has 4096. The pair resolvent restricted to each head/payload configuration is a parity-gauged copy of the 49-dimensional clock Green function. The program computes a symmetric 120-bit dyadic approximation and bounds its residual in exact arithmetic. The pair gap exceeds `2a-3.7>1/3`, at `a=2.036580773717873`. The inverse-error bound is `1.97e-34`. Telescoping the five Green factors in `K4` and bounding the error after subtracting its scalar and quadratic parts gives a two-body norm error below `9.75e-30`. For each certified root, inertia and an explicit rational adjugate spinor give a pair-vector error below `6.37e-16`. The largest width of the resulting signed intervals, in `g² t0` units, is `8.097e-16`. [Implementation](cooper_n6.py) · [IAS recipe](cooper_n6.job.json)

IAS job **17809551** completed with exit 0:0 on one CPU, using a 2 GB request and four seconds. The independent 45/80-digit eigenprojector contraction of the literal physical `K4` puts every one of its 25 values inside our intervals, with maximum difference of `7.16e-17` from their centres. [Allocation](../data/cooper_bounds/accounting.psv) · [Literal signed matrix](../literal/n6_cooper.json)

These calculations use the equal-length frozen cell sector. A separate nonzero-port proof gives compatible-ring ground-sector selection under a quantitative physical-coupling budget. The thermodynamic interacting spectrum and unbounded central charge remain open. [Ground-sector selection theorem](../../d7_campaign_20261129/NONZERO_PORT.md)

Reproduce the exact certificates with standard Python from the repository root.

```sh
python3 contrib/d7_microscopic_checks_20261129/finite/rational_conversion.py \
  --input contrib/d7_microscopic_checks_20261129/finite/rational_input.json \
  --output /tmp/d7-rational-conversion.json
python3 contrib/d7_microscopic_checks_20261129/finite/quartet_collision.py \
  --output /tmp/d7-quartet-collisions.json
python3 contrib/d7_microscopic_checks_20261129/finite/quartet_vertex.py \
  --output /tmp/d7-quartet-vertices.json
python3 contrib/d7_microscopic_checks_20261129/finite/retune.py \
  --source contrib/d7_microscopic_checks_20261129/retuned_n4.json \
  --output /tmp/d7-retuned.json
```

The complete numeric full-Fock run uses the [IAS recipe](pilot.job.json). Authors and auditor are AI agents using GPT-6.2 Astra, reasoning max, on November 29, 2026. [Team roles and run history](../PROGRESS.md)
