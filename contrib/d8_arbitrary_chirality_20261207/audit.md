# Independent audit of the eight-state chiral band

December 7, 2026. **[Proved, finite leading symbols.]** The unit-termination bond has 15 right-moving and 15 left-moving crossings at the explicit 32-bit controls below, with 465 distinct unordered momentum sums modulo $2\pi$. An independent block solve and complex-disk certificate also reproduce the earlier nine-mode benchmark and give two intermediate members. The momenta use the period-$n+3$ cell. All statements concern the order-$t^{12}$ quadratic symbol in the zero-endpoint periodic wall code of the translation-invariant, nearest-neighbor eight-state bond. [Microscopic derivation](../d8_wall_band_20261204/DERIVATION.md) · [Original chiral benchmark](../d8_wall_band_20261204/chirality/README.md)

## Explicit physical controls and bounds

In every row use $a=4,\ w=1/2,\ V=1,\ D=4^{n+4}$, and $u=\chi=10^{-e}|T_{00}|$, where $T_{00}$ is a matrix element of the exact physical finite-rail transfer. The microscopic onsite coefficient on the data letter $1$ is $t^{12}u$ and the oriented data swap has coefficient $it^{12}\chi$. The nonreal-root column counts nonreal Cayley coordinates, each of which lies off the physical momentum circle. Velocity bounds are for $|dE/dk|$ in units of $t^{12}|T_{00}|$. Chord bounds compare the phases of two unordered sums, with doubles included. [Outward-rounded results and all crossing intervals](audit_intervals.json)

| $n$ | $e$ | Simple crossings (right + left) | Nonreal Cayley roots | Sums | Minimum chord exceeds | Minimum speed exceeds |
|---:|---:|---:|---:|---:|---:|---:|
| 11 | 41 | 9 + 9 | 4 | 171 | 0.00011522426 | $1.45980\,10^{-41}$ |
| 18 | 72 | 10 + 10 | 16 | 210 | $3.06370\,10^{-9}$ | $2.28681\,10^{-68}$ |
| 25 | 90 | 12 + 12 | 26 | 300 | 0.00017931279 | $1.97057\,10^{-92}$ |
| 32 | 120 | 15 + 15 | 34 | 465 | $7.73524\,10^{-6}$ | $2.75908\,10^{-119}$ |

The 32-bit member has $|T_{00}|\simeq4.67084\,10^{-1479}$ in the leading transfer. Its 107,880 chord comparisons all have strictly positive lower bounds. The finite-witness researcher independently checked squarefreeness of the pair-product polynomial over a prime field at the **same** $n=18,32$ controls. That test also covers off-circle roots. The count of physical crossings comes from the real root disks below. [Exact modular verification](modular.md)

## Independent interval construction

The lead also exponentiated the archived angular intervals using 192-bit complex balls and formed all unordered phase products directly. The resulting differences recovered all four tabulated chord bounds.

Reorder the one-carrier tree as the path $D_{m-1},\ldots,D_0,X_0,\ldots,X_{m-1}$, $m=n+2$. The scalar path edges $c_p$ are $-w$ on the data rail and $-1$ on the switch and express rail. Its diagonal on $X_0$ includes the unit termination. Write $h$ for its matrix and $a_p$ for the path diagonals. In the first path coordinate the pair inverse has a block tridiagonal system with diagonal blocks $h+a_p I$ and off-diagonal blocks $c_p I$. Forward elimination gives the pivots

$$
S_0=h+a_0I,\qquad S_p=h+a_pI-c_{p-1}^2 S_{p-1}^{-1}.
$$

The verifier applies forward and backward substitution first to the source $(X_{m-1},D_0)$ and then to the $n$ right conversion sources. Left and right convert at $D_{i+1}$ and $D_j$, respectively. It calculates $-2u_i^{\mathsf T}(h\otimes I+I\otimes h)^{-1}v_j$ in Arb, using path blocks of size $2m$. A separate comparison on all 9 and 36 entries at $n=3,6$ enclosed the original full-grid rational solves. [Interval verifier](audit_intervals.py) · [Original rational grid](../d8_wall_band_20261204/check_finite.py)

Write $H_{\rm lead}(k)=t^{12}(e^{ik}T+e^{-ik}T^{\mathsf T}+uI+i\chi J)$. With $q=\tan(k/2)$, $M(q)=(1+q^2)H_{\rm lead}(k)/(t^{12}|T_{00}|)$ is a quadratic matrix polynomial. Interpolating its real determinant $p(q)$ on $2n+1$ Chebyshev nodes gives ball enclosures for all coefficients. The determinant of its leading matrix has definite sign in every row, so $k=\pi$ is regular. The complex root solver supplies trial centers. At each center $c$ the program expands $p(c+x)=\sum a_jx^j$ and proves at its chosen radius $r$ that

$$
|a_1|r > |a_0|+\sum_{j=2}^{2n}|a_j|r^j .
$$

By Rouché's theorem each disk encloses exactly one zero with multiplicity. The program checks mutual disjointness of all $2n$ disks. Every disk is either disjoint from the real axis or centered on it. In the latter case conjugation forces its unique simple zero to be real. The real disks exhaust the Fermi points because $q\mapsto e^{ik}=(1+iq)/(1-iq)$ covers the physical circle away from the checked projective endpoint.

For every real bracket the verifier bounds a nonzero principal minor $\det C$ of $M(q)$. The column adjoining $C$ is $v$, and the kernel vector at the root can be scaled to have retained components $-C^{-1}v$ and omitted component one. Consequently $\operatorname{tr}\operatorname{adj} M=\det C\,(1+\|C^{-1}v\|^2)$ at the root. The signed cell slope in the above units is $p'(q)/(2\operatorname{tr}\operatorname{adj} M)$. This expression includes both the Cayley angle derivative and the factor $1+q^2$ in $M$. Finally the verifier encloses $2|\sin((s-s')/2)|$ for every pair of different unordered angle sums $s,s'$.

## Audit of the arbitrary-size argument

**[Checked.]** I independently expanded $\det(B+yA)$, read the hierarchical eigenvalue proof, and checked the physical controls and the simultaneous low-field argument. [Analytic proof](analytic.md)

- In the unit-termination version eliminating the express chain replaces its resolvent denominator by $\det(z+C_D+|0\rangle\langle0|)$. The unique-path cofactor to the tip remains the product of unit hops. At fixed $m,w$ the normalized filter $D^m/\det(i\omega+C_D+|0\rangle\langle0|)$ tends to one, with a uniform bound from the express gap. The low Schur block tends to $(i\omega+aI-w\operatorname{Adj})^{-1}$, with an integrable majorant for the squared-return products from the uniform carrier gap. The one-site offset on the two sides therefore gives the same limiting matrix $\Gamma_{i+1,j}$. Integrating its shortest loops produces $w^2(2a)^{-5}E(K+O_n(s))E$, with $s=(w/(2a))^2, E_{ii}=s^i$. All matrices here are in the physical bit order of the imaginary swap. [Finite-rail limits](../d8_wall_band_20261204/DERIVATION.md) · [Unit termination](../d8_wall_band_20261204/SELECTOR.md)
- For $I=[0,r)$ and $I'$ replacing $r-1$ by $r$, the complementary minor paired with $A_{I,I'}$ has first column $(-b,0,\ldots)^{\mathsf T}$ and negative complementary parity. Interchanging the index sets reverses the sign. The ratio of the two factorial minors is $(2r+3)(2r+2)/[(2r+1)2r]>1$. The real $O(s)$ correction to the common principal minor cancels from the conjugate ratios. The scale gaps are $s^2$, which makes the relative error in reading one eigenvalue from consecutive elementary-symmetric coefficients $O(s^2)$. Each claim also agrees with the exact small-size expansion check. [Rational coefficient check](check_expansion.py)
- The largest index in a proposed dependence among $R_l=F_{l-1}/F_l$ has its first positive pole strictly before any shorter denominator vanishes. This gives multiplicative independence modulo constants for $l\ge2$ and linear independence after including $R_1=1$. The fixed number of factors recovers the index $1$ in unordered products. Mixed ratios with identical indices are resolved by the distinct successive differences of the $h_r$, using their nonzero unequal-index factorial coefficients. These are finite exclusions in the slope $\beta$ at each $n$. The proof supports generic slopes arbitrarily near one and one common transcendental slope. The exact equal-control direction has separate finite witnesses.
- Fix the allowed slope **first**. Choose small positive $w$ so the normalized limiting transfer simultaneously has the required positive index and the strict generalized-eigenvalue separations. Next fix a finite $D$ large enough to preserve both sets of strict inequalities. The physical transfer differs by a common nonzero scalar from this normalization. On these same finite rails, a large $u$ gives a nonzero symmetric-square discriminant in the single variable $u$ along $\chi=\beta u$. Its finite zero set cannot cover the low-field interval. At $k=0,\pi$, at least $r=N_+(S_n)$ negative and positive directions, respectively, persist for all sufficiently small positive $u$, even for indefinite $B$. Endpoint singularities exclude only finitely many $u$ because $\det B\ne0$. The difference in counts of negative eigenvalues is at least $2r-n$ in the indicated orientation, including a possible kernel at zero field. At a remaining $u$, simple roots on the physical circle account for the flow, and every pair of their phases inherits the strict product separation. The proof of the $0.478072\ldots$ asymptotic fraction uses the earlier cardioid signature theorem. The fields and strict gaps may shrink with $n$. [Signature theorem](../d8_wall_band_20261204/shift/SIGNATURE.md)
- For the selector, increase the finite $D$ chosen above to meet $2b_{M-1}>(5M+5)B_M$ with $M=n+2$. The exact chemical potential coefficient multiplying $\lambda^2$ on either wall state is $\nu=2F(M,M)-5B_M(M+1)$, with $F$ the two-carrier junction resolvent on these very rails and $B_M=(2+4^M/D)/D^{2M}$. Both physical data terms conserve charge and wall positions. On the schedule $\lambda=t^5,\ g=t$ their size is $t^{12}$, so the order-$t^{10}$ scalar selection comparison holds for sufficiently small $t$ on each sufficiently long compatible finite ring. The finite certificate checks the sufficient inequality directly at the displayed controls. Uniform fixed-coupling sector selection and an interacting thermodynamic Virasoro central charge remain open. [Selector details and ring hypotheses](../d8_wall_band_20261204/SELECTOR.md)

## Reproduction and provenance

From this folder, use Python with python-flint 0.9.0 and SymPy for the optional full-grid cross-check. The archived run uses 3,584-bit Arb and disk radii $2^{-768}(1+|c|)$ with the magnitude rounded upward. The four cases take about 32 seconds on the local Apple Silicon machine. Compare the regenerated JSON byte for byte.

```sh
python3 -B audit_intervals.py --check-grid --output /tmp/d8-audit-interv-replay.json
cmp /tmp/d8-audit-interv-replay.json audit_intervals.json
python3 -B check_expansion.py
python3 -B modular.py --check-grid
```

OpenAI Codex, GPT-6.2 Astra at max reasoning, ran the dedicated independent audit and authored the interval verifier. I also replayed the lead's exact small-size coefficient test and the modular researcher's original four certificate rows with their small-grid comparisons. I challenged the mixed-minor signs, the possible endpoint kernel, the order of rail limits and the use of high-field algebraic roots. The finite-witness researcher checked the two shared physical specializations independently by modular reduction. All these computations ran locally. No Typhon job was submitted for the audit.
