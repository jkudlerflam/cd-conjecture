# Matrix-weighted contact sums

**[proved]** Use the hypotheses of
[the tagged theorem](../tagged_vacancy_20261218/README.md) on the
labelled cover. Let $\Psi$ be a minimizing vector there,
$A_j=1_{\{g_j=0\}}$, and
$\alpha=\rho-\sin^2(\pi\rho)/(\pi^2\rho)$ at the actual density.
For arbitrary internal matrices $b_i$ of norm at most one, on
**every** interval of material labels $I$,

$$
 \frac{1}{|I|}\left\|\sum_{i\in I}(A_i-\alpha)b_i\Psi\right\|
                      \longrightarrow0                        \tag{1}
$$

as $L\to\infty,\ s\to0,\ |I|\to\infty$ at densities in a fixed compact
subset of $(0,1)$. The same holds with the maximum over prefixes in
the following sense. The expectation of the maximum of the squared
conditional internal norms, divided by $|I|^2$, tends to zero. Here
one fixes the charge configuration, takes the internal vector on
that configuration, maximizes its squared output norm over prefixes,
and sums over configurations. No commutation relations between the
$b_i$ are required.

## The limiting sequence indexed by particles

In any pointed limit the diagonal gap distribution on a fixed
finite block is the particle Palm distribution of the ordinary
Fermi sea. It is the law of the successive gaps conditional on
occupation of site zero, with that particle given label zero.
Indeed the proof in [PALM](../tagged_vacancy_20261218/PALM.md)
gives the assertion jointly with an arbitrary internal contraction:
test $n_0$ times any physical cylinder event at the cut and then
take successively larger cylinders to specify a gap event. Gap
tightness holds by [INTERVAL](../tagged_vacancy_20261218/INTERVAL.md).
In particular for fixed label distance the centered two-contact
expectation with an internal contraction factors in the limit.
Write $C_l$ for the covariance at label distance $l$ in this
Palm law.

## No atoms under shifts by a particle

Here are details that address a possible distinction between
physical and material shifts. Use $T$ for the physical shift of
the occupation process, with $n_0(T\omega)=n_1(\omega)$.
The Fermi sea on occupation variables is mixing. Its finite joint
occupation moments are determinants of the restricted sine kernel,
and translating two fixed cylinders far apart makes the connecting
entries vanish. This proves mixing by cylinder approximation.
Almost every configuration has infinitely many occupied sites on
both sides, also by the elementary variance bound for the particle
count below. The return shift on $n_0=1$ preserves the conditional
probability, by partitioning according to the first return distance.

Suppose a nonzero square-integrable function of the return system is
an eigenfunction with eigenvalue $\zeta$, $|\zeta|=1$. For $\zeta=1$
it is constant since an invariant event extends to a shift-invariant
event by filling in the stretches between particles. The modulus
in the general case is therefore constant, which we set to one.
Extend the function $F$ from occupied sites by using its value at
the next occupied site, including the present one if occupied. Then

$$
              F(T\omega)=\zeta^{n_0(\omega)}F(\omega).
$$

For $\zeta\ne1$ this is impossible. In fact any two fixed bounded
cylinder functions $a,b$ satisfy
$$
 \mathbb E\!\left[a\,(b\circ T^m)\,
                 \zeta^{\sum_{x=0}^{m-1} n_x}\right]\to0.     \tag{2}
$$
It suffices to take products of $(-1)^{n_x}$ by expanding on
the finite cubes. This changes the phase on only a bounded number
of sites. For a diagonal unitary $U$, equal to one off a finite
set $S$, the expectation of the product of $U_{xx}^{n_x}$ is

$$
      \det(1+(U-1)\Pi)=\det_{\operatorname{ran}\Pi}(\Pi U\Pi),
$$

where $\Pi$ is the infinite Fermi projection. This finite-rank
determinant identity follows by expanding the minors on $S$ and
using $\det(1+AB)=\det(1+BA)$ on the nontrivial subspace. The
squared modulus is at most
$\exp[-\|(1-\Pi)U\Pi\|_{\rm HS}^2]$ by taking the product with
its adjoint and using $1-z\le e^{-z}$. For $U$ equal to $\zeta$
on the interval and one elsewhere the squared Hilbert–Schmidt norm
is
$$
     |1-\zeta|^2\sum_{x\in[0,m),\ y\notin[0,m)}|\Pi(x,y)|^2 .
$$
The sum is also the number variance. It grows logarithmically
by $\sum_{d=1}^m\sin^2(k_F d)/d=\frac12\log m+O_\rho(1)$ and
the bounded tail $m\sum_{d>m}d^{-2}$. Changing the phase on a
fixed number of sites changes the Hilbert–Schmidt norm by at most
a constant. This proves (2). Approximating $F,\overline F$ in
$L^2$ by bounded cylinder functions now contradicts the iterated
eigenfunction equation, whose corresponding expectation with the
conjugate phase is one.

Thus the return shift has no nonconstant eigenfunctions.
The spectral measure $\sigma$ of the centered contact for this
unitary shift has no atoms. This last fact also follows from the
spectral projection formula for the mass at an eigenvalue.
In particular

$$
                     \frac1m\sum_{l=0}^{m-1}|C_l|\to0.
$$

Indeed apply Cauchy–Schwarz and express the average of $|C_l|^2$
as a double integral of $m^{-1}\sum_{l=0}^{m-1}(z\overline w)^l$
against $\sigma\otimes\sigma$. The diagonal has zero measure
and the integrand is bounded by one.

## Return to the array

For a fixed block of size $m$, expand the squared norm in (1).
The internal test at indices $i,j$ is $b_i^\dagger b_j$.
In any subsequence with density converging to an interior $\rho_*$
the factorization gives a limiting upper bound
$m^{-2}\sum_{i,j=1}^m|C_{i-j}|$ at that density, uniformly over
positions and matrices. Otherwise use the violating positions as
the distinguished labels in the subsequence argument. This bound
tends to zero as $m$ grows. Split a much longer interval into
blocks of size $m$ plus a shorter remainder and use the triangle
inequality. Taking fixed $m$ first proves (1). For the prefix
version take a grid of $K$ equally spaced prefix lengths. The
maximum squared norm on that finite grid is bounded by their sum.
The additional norm between grid points is at most
$(|I|/K+1)$ times the input norm pointwise. Take $K$ large after
the limit for the fixed grid. This proves the strengthening.
