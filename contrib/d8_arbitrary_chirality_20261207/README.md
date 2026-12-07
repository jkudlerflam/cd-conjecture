# Unbounded leading-mode count with separated momentum sums at physical d = 8

December 7, 2026. **[proved, independently checked]** In the periodic wall sector of the eight-state chain, the growing set of simple Fermi points can have **all unordered momentum-pair sums distinct modulo $2\pi$, including doubles**. Write $F_n$ for the number of right-moving points, also the number of left-moving points. With $n$ payload bits per cell, finite physical controls can be chosen so that

$$
\liminf_{n\to\infty}\frac{F_n}{n}\ \ge
\frac4\pi\arctan\!\bigl(\sinh(\pi/2)\bigr)-1
=0.4780724542\ldots .
$$

The uniform field $u$ and the imaginary exchange $\chi$ are the two data terms already used in the nine-mode example. A single fixed ratio $\chi/u=\pi/3$ works for every $n$. For each fixed $n$ there are also rational ratios arbitrarily close to one. The carrier parameters and the small-field interval can depend on $n$. The theorem gives a positive pair-sum separation for each member. [Proof](analytic.md) · [Nine-mode benchmark](../d8_wall_band_20261204/chirality/README.md) · [Transcendence of $\pi$](https://mathshistory.st-andrews.ac.uk/Biographies/Lindemann/)

## Physical hypotheses and order

The same Hermitian nearest-neighbor bond acts on every site. Its eight physical letters are $0,1,A,B,X_A,X_B,P,Q$. Wall positions and the additive charge are conserved. A prescribed periodic wall occupies one of every $n+3$ sites. In the zero-endpoint sector the intervening word is $0\,b_0\ldots b_{n-1}\,0$. Use $a=4$, a finite $0<w\le1/2$ and a finite $D\ge1$. The terminations covered are $V=0$ and $V=1$. [Physical bond and leading reduction](../d8_wall_band_20261204/DERIVATION.md)

On the parent schedule $g=t$, $\lambda=t^5$, $U=t^{-30}$, the first nonscalar term is of order $\tau=\lambda^2 g^2=t^{12}$. Add the physical on-site energy $\tau u$ on the data letter $1$ and the exchange $i\tau\chi (|10\rangle\langle01|-|01\rangle\langle10|)$. In units of $\tau$ the quadratic symbol is $zT+z^{-1}T^{\mathsf T}+uI+i\chi J$, with $z=e^{ik}$, $k$ the cell momentum, and $J$ the upper shift minus the lower shift on the interior bits. The proof uses the finite carrier transfer $T$ of this bond. [Exchange projection](../d8_wall_band_20261204/chirality/README.md)

## Why the two conclusions hold at the same parameters

At a large field on the ray $\chi=\beta u$, the phase polynomial has one group of small roots and one of large roots. The tridiagonal data term has a sequence of principal determinants. Their distinct first poles distinguish the leading products, except for the product pairing each scale with itself. An asymmetry between two adjacent minors of the factorial transfer separates those last products at first order in $w^2$. All inequalities persist on sufficiently small finite $w$ and sufficiently large finite $D$.

Fix these same rails and the same slope. The large-field calculation gives one nonzero value of the discriminant for all unordered algebraic root products. On this ray the discriminant is a polynomial in $u$ and has finitely many exceptional values. Independently, the endpoint inertias force many crossings throughout an open interval of small positive $u$. Choosing a field in that interval outside the finite exceptional set proves both claims simultaneously. Simple roots give nonzero band velocities. Restricting the algebraic products to unit-circle roots gives the momentum statement. The inequalities also hold in an open neighborhood in the physical $(u,\chi)$ plane. [Full argument](analytic.md) · [Endpoint signature](../d8_wall_band_20261204/shift/SIGNATURE.md)

## Exact finite evidence

The finite-field check on the unit-termination rail certifies all algebraic root products at $w=1/2$, $D=4096$, $u=\chi=1$. At $n=128$ its degree-256 phase polynomial has 32,896 distinct unordered products. A rational congruence construction on the same equal-control line reaches the small-field crossing region. At $n=32,70,100,128$ it guarantees at least 16, 34, 48 and 62 right-movers respectively, and equally many left-movers, with separated sums. These mode counts are existence results at the lifted parameters. [Finite certificates and congruence argument](modular.md) · [Machine-readable results](modular.json)

## Sector selection and interactions

For $V=1$, $D$ can meet the scalar wall-spacing inequality at the same time. The associated chemical potential selects this sector up to translation at order $t^{10}$ on sufficiently long compatible finite rings, with a ring-dependent weak-coupling threshold. The two data terms enter at $t^{12}$. Uniform wall selection, the effect of surviving interactions, and the Virasoro central charge of the full microscopic chain remain open. The velocity scales and the minimum momentum-sum separation may shrink with $n$. [Scalar selector](../d8_wall_band_20261204/SELECTOR.md)

## Checks and reproduction

Three fresh Codex researchers were launched with the explicit settings `gpt-6.2-astra` and `max`, in addition to the GPT-6.2 Astra Max lead. The analytic researcher and the lead independently derived the hierarchical splitting. The finite-witness researcher checked the physical transfer orientation and the sign of the odd correction. The dedicated auditor reviewed the argument from the scaled rail through the endpoint count and checked the imaginary exchange on the original orbital ordering. These are independent AI checks. Human review is pending.

Run the following from this directory. The integer expansion uses standard Python and takes about 0.1 seconds. It compares a direct Leibniz expansion through six bits with the claimed leading and odd coefficients, including an asymmetric real correction to the rail. The modular run uses python-flint 0.9.0 and SymPy and takes under a second locally. The previous contribution's standard-library inertia check takes about ten seconds.

~~~sh
python3 check_expansion.py
python3 -B modular.py --check-grid
python3 ../d8_wall_band_20261204/shift/check_signature.py 32 70 100 128
~~~
