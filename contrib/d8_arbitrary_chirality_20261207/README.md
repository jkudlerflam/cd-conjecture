# Unbounded leading-mode count with separated momentum sums at physical d = 8

December 7, 2026. **[proved, independently checked]** In the periodic wall sector of the eight-state chain, the growing set of simple Fermi points can have **all unordered momentum-pair sums distinct modulo $2\pi$, including doubles**. Write $F_n$ for the number of right-moving points, also the number of left-moving points. With $n$ payload bits per cell, finite physical controls can be chosen so that

$$
\liminf_{n\to\infty}\frac{F_n}{n}\ \ge
\frac4\pi\arctan\!\bigl(\sinh(\pi/2)\bigr)-1
=0.4780724542\ldots .
$$

The uniform field $u$ and the imaginary exchange $\chi$ are the two data terms already used in the nine-mode example. A single fixed ratio $\chi/u=\pi/3$ works for every $n$. A rational ratio arbitrarily close to one can also be found for each $n$ by testing $O(n^4)$ candidates. The exact test accepts $101/100$ at $n=2,8,18,32$. The carrier parameters and the small-field interval can depend on $n$. The theorem gives a positive pair-sum separation for each member. [Proof and rational construction](analytic.md) · [Exact search](rational_slope.py) · [Nine-mode benchmark](../d8_wall_band_20261204/chirality/README.md) · [Transcendence of $\pi$](https://mathshistory.st-andrews.ac.uk/Biographies/Lindemann/)

## Physical hypotheses and order

The same Hermitian nearest-neighbor bond acts on every site. Its eight physical letters are $0,1,A,B,X_A,X_B,P,Q$. Wall positions and the additive charge are conserved. A prescribed periodic wall occupies one of every $n+3$ sites. In the zero-endpoint sector the intervening word is $0\,b_0\ldots b_{n-1}\,0$. Use $a=4$, a finite $0<w\le1/2$ and a finite $D\ge1$. The terminations covered are $V=0$ and $V=1$. [Physical bond and leading reduction](../d8_wall_band_20261204/DERIVATION.md)

On the parent schedule $g=t$, $\lambda=t^5$, $U=t^{-30}$, the first nonscalar term is of order $\tau=\lambda^2 g^2=t^{12}$. Add the physical on-site energy $\tau u$ on the data letter $1$ and the exchange $i\tau\chi (|10\rangle\langle01|-|01\rangle\langle10|)$. In units of $\tau$ the quadratic symbol is $zT+z^{-1}T^{\mathsf T}+uI+i\chi J$, with $z=e^{ik}$, $k$ the cell momentum, and $J$ the upper shift minus the lower shift on the interior bits. The proof uses the finite carrier transfer $T$ of this bond. [Exchange projection](../d8_wall_band_20261204/chirality/README.md)

## Why the two conclusions hold at the same parameters

At a large field on the ray $\chi=\beta u$, the phase polynomial has one group of small roots and one of large roots. The tridiagonal data term has a sequence of principal determinants. Their distinct first poles distinguish the leading products, except for the product pairing each scale with itself. An asymmetry between two adjacent minors of the factorial transfer separates those last products at first order in $w^2$. All inequalities persist on sufficiently small finite $w$ and sufficiently large finite $D$.

Fix these same rails and the same slope. The large-field calculation gives one nonzero value of the discriminant for all unordered algebraic root products. On this ray the discriminant is a polynomial in $u$ and has finitely many exceptional values. Independently, the endpoint inertias force many crossings throughout an open interval of small positive $u$. Choosing a field in that interval outside the finite exceptional set proves both claims simultaneously. Simple roots give nonzero band velocities. Restricting the algebraic products to unit-circle roots gives the momentum statement. The inequalities also hold in an open neighborhood in the physical $(u,\chi)$ plane. [Full argument](analytic.md) · [Endpoint signature](../d8_wall_band_20261204/shift/SIGNATURE.md)

## Exact finite evidence

At $a=4$, $w=1/2$, $V=1$, $D=4^{n+4}$, choose $u=\chi=10^{-e}|T_{00}|$. A complete interval calculation gives the following larger members. The chord compares $e^{i(k_a+k_b)}$ for two distinct unordered pairs, including doubles. [Interval audit and controls](audit.md) · [All crossing intervals and velocity bounds](audit_intervals.json)

| Payload bits $n$ | $e$ | Right + left movers | Distinct physical sums | Minimum chord exceeds |
|---:|---:|---:|---:|---:|
| 18 | 72 | 10 + 10 | 210 | $3.06370\times10^{-9}$ |
| 25 | 90 | 12 + 12 | 300 | $1.79312\times10^{-4}$ |
| 32 | 120 | 15 + 15 | 465 | $7.73524\times10^{-6}$ |

At $n=32$, 30 of the 64 Cayley roots are real and the other 34 are off the physical momentum circle. The minimum absolute cell velocity exceeds $2.75908\times10^{-119}\,\tau|T_{00}|$, with $|T_{00}|\simeq4.67084\times10^{-1479}$. At these exact $n=18,32$ controls an independent modular test also separates every product involving off-circle roots. [Same-control algebraic checks](modular.md)

The finite-field check on the unit-termination rail certifies all algebraic root products at $w=1/2$, $D=4096$, $u=\chi=1$. At $n=128$ its degree-256 phase polynomial has 32,896 distinct unordered products. A rational congruence construction on the same equal-control line reaches the small-field crossing region. At $n=32,70,100,128$ it guarantees at least 16, 34, 48 and 62 right-movers respectively, and equally many left-movers, with separated sums. These mode counts are existence results at the lifted parameters. [Finite certificates and congruence argument](modular.md) · [Machine-readable results](modular.json)

Exact equality of the weak coefficients along an unbounded sequence remains open. On $\chi=u$ the two-site path determinant in the hierarchical proof vanishes, $F_2(i)=0$. The modular congruences establish separation with equal coefficients at the four finite sizes above.

## Sector selection and interactions

For $V=1$, $D$ can meet the scalar wall-spacing inequality at the same time. The associated chemical potential selects this sector up to translation at order $t^{10}$ on sufficiently long compatible finite rings, with a ring-dependent weak-coupling threshold. The two data terms enter at $t^{12}$. Uniform wall selection, the effect of surviving interactions, and the Virasoro central charge of the full microscopic chain remain open. The velocity scales and the minimum momentum-sum separation may shrink with $n$. [Scalar selector](../d8_wall_band_20261204/SELECTOR.md)

## Checks and reproduction

The lead used GPT-6.2 Astra with max reasoning and launched each of the following fresh workers with `model=gpt-6.2-astra` and `reasoning_effort=max` on December 7. Work began from synchronized `main` at `0ae45296`.

| Launched worker | Calculation and cross-check |
|---|---|
| `/root/analytic` | Derived the hierarchical splitting independently of the lead, wrote the proof, and replayed the modular certificates and integer expansions. |
| `/root/witness` | Derived the finite-rail residue formula, compared it with the rational two-carrier solve, and checked the proof's physical bit order and first odd coefficient. Recomputed the modular witnesses at the auditor's exact 18- and 32-bit controls. |
| `/root/auditor` | Independently solved the full two-carrier system by block elimination and isolated all physical crossings. Challenged the complementary-minor signs, the endpoint kernel, finite-rail limits, the scalar-selector parameter choice and the rational-slope bound. |

The lead checked the expansions by a direct integer determinant, implemented the constructive rational search, replayed the finite inertia counts, and matched both complete certificate files byte for byte. All checks ran locally. Human review and thermodynamic matching remain open. The first two published checkpoints record the modular test and the all-size proof. [Finite checkpoint](https://github.com/jkudlerflam/cd-conjecture/commit/b39442a1ded591482db5bff5e1a917908e7722ec) · [Theorem checkpoint](https://github.com/jkudlerflam/cd-conjecture/commit/75929ce99cc1c6bcbbb2b4c093f88834603359b2)

Run the following from this directory. The exact expansion and rational search use standard Python and take about 0.1 seconds together. The expansion includes an asymmetric real correction to the rail at sizes one through six. The modular and interval checks use python-flint 0.9.0 and SymPy and take about 0.7 and 32 seconds respectively on the development machine. The finite inertia check takes about nine seconds. The round used no Typhon jobs.

~~~sh
python3 -B check_expansion.py
python3 -B rational_slope.py --q 99 2 8 18 32
python3 -B modular.py --check-grid --output /tmp/d8-modular-replay.json
cmp /tmp/d8-modular-replay.json modular.json
python3 -B audit_intervals.py --check-grid --output /tmp/d8-interval-replay.json
cmp /tmp/d8-interval-replay.json audit_intervals.json
python3 ../d8_wall_band_20261204/shift/check_signature.py 32 70 100 128
~~~
