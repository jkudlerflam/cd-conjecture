# A growing-interval entropy theorem and a wider thermal window at d = 8

**[Proved]** The physical ground-state entropy on growing intervals has
the free-band logarithmic coefficient in a simultaneous limit. The
pressure comparison works on **both sides** for the full physical chain
down to $T\gg t^{14}$. On compatible rings with $Jt^2\to0$ the actual
low levels and finite-aspect-ratio partition function approach those
of the free spin code. The coupling varies in these limits. The
Virasoro central charge of a fixed Hamiltonian remains open.

## Which chains and scales

Take the Hermitian one-site translation-invariant nearest-neighbour
eight-state bond with the two wall letters, six bulk levels and
[unit-terminated selector](../d8_gibbs_walls_20261218/README.md).
Fix $n\ge1$, $M=n+2$, $b=n+3$, $a=4$, $0<w\le1$, $D\ge1$ satisfying
either scalar test, $\nu=2F(M,M)-5b B_M$ in selector notation,
$g=t$, $\lambda=t^5$, $U=t^{-30}$ and $\tau=t^{12}$. Allow a fixed
right-endpoint weight $p>0$ as in [the cubic calculation](../d8_cubic_20261218/README.md),
including $p=1$. Fix the physical data field and exchange at $u\tau$
and $\chi\tau$. Require that the [leading symbol](../d8_microscopic_matching_20261207/NORMAL_FORM.md)

$$
 h(k)=e^{ik}T_0+e^{-ik}T_0^\mathsf T+uI+i\chi{\sf J}
$$

has $2F>0$ simple transverse single-band zeros and no others. $T_0$
is the hopping matrix and $\mathsf J$ the upper shift minus the lower one.
Use $v_i$ for the signed slopes at these crossings in **cell momentum
and units of $\tau$**. All constants can depend on these fixed controls,
including small velocities. No pair-sum hypothesis is needed.
The [arbitrary-size construction](../d8_arbitrary_chirality_20261207/README.md)
can use unit termination, sufficiently large finite $D$ for both the
band and the scalar test, with $\liminf F_n/n\ge0.47807245\ldots$.
Thus the logarithmic coefficients in the following limits are unbounded
at fixed local dimension. There is no uniformity in $n$.

## Results

Use natural logarithms. Write $L=bJ$ and take compatible rings.

1. **[Interval entropy](ENTROPY.md).** For any ground state invariant
   under charge and cell translations in a selected sector, or invariant
   under charge and physical translations on the full chain,

   $$
     S(\ell)=(F/3+o(1))\log\ell
     \quad \text{if } \ell,J\to\infty,\quad t\downarrow0,\quad
                   \ell/J+\ell t^2\to0 .
   $$

   The interval has $\ell$ cells. This strengthens the [fixed-interval
   then large-interval limit](../d8_microscopic_matching_20261207/LOW_ENERGY.md).
   The ring itself can be arbitrarily long compared with $t^{-2}$.

2. **[Full pressure and entropy](PHYSICAL.md).** Take the thermodynamic
   limit for each $t,T$. Per $b$ physical sites, with
   $A=(\pi/12)\sum_{i=1}^{2F}|v_i|^{-1}$,

   $$
    e(t)-f(t,T)=(A+o(1))T^2/\tau,\qquad
    s_{\rm th}(t,T)=(2A+o(1))T/\tau
    \quad \text{if } t^{14}\ll T\ll t^{12}.
   $$

   Here both scale separations mean ratios tending to zero. This
   improves the power in [Theorem W](../d8_lemmaE_20261211/c_notion/README.md)
   and supplies the second side of the full-chain statement. The
   physical energy density is determined through its free-sea
   expectation at orders 14 and 15 with $O_n(t^{16})$ error.

3. **[Finite-size spectrum and trace](PHYSICAL.md).** If $Jt^2\to0$
   with $J\to\infty$, in units $\tau/J$ the full bounded low levels
   relative to $Je(t)$ agree to $o(1)$ with $b$ copies of the free spin
   levels relative to their bulk energy. This includes the two physical
   fermion parity twists, and the whole centered thermal trace at
   inverse temperature $a' J/\tau$ for fixed $a'>0$.
   [An explicit subsequence and character](CASIMIR.md) attain the
   ground offset $-(\pi/12)\sum_i|v_i|$, retaining the periodic
   zero-mode multiplicity.

The [free-sea form estimate](ENERGY.md) is the common ingredient. After
normal ordering, mixed terms are controlled by the excitation density.
For pure creation vertices the only potentially logarithmic estimate
is quadratic, where translation and charge conservation exclude two
simultaneously soft fields at a single simple crossing. Higher vertices
are summable by splitting at their largest energy. This gives a
quadratic error after subtracting the first-order vacuum expectation.
For entropy, only $O(\log\ell)$ modes of the restricted sea away from
occupations zero and one need a strong state approximation.

## Checks and provenance

Written and checked by OpenAI Codex (GPT-6), December 18, 2026.
These are same-model checks. No independent or human review is claimed.
The proofs above are analytic. The free-interval input uses
[Basor, Ehrhardt and Virtanen](https://arxiv.org/pdf/2307.00825)
as detailed in [the existing free proof](../d8_microscopic_matching_20261207/FREE_ENTROPY.md).

**[Numerical]** Run `python3 -B check.py` here with NumPy, a few seconds
on one CPU. The test symbol has diagonals $-2\cos k$ and upper entry
$e^{ik}$ with two pairs of rational-angle crossings. It tests the two
spin parity sectors by literal local Jordan–Wigner strings at $J=3,4,5$,
the two form inequalities for onsite interactions at strength $1/J$,
and the finite-grid covariance comparison. The largest free-spectrum
discrepancy was $2.6\,10^{-14}$. At $J=3072$ and aspect parameter
$0.43$ the scaled offset and trace differed from the limiting formulas
by $2.3\,10^{-7}$ and $2.3\,10^{-6}$ or less. These benchmarks exercise
the general lemmas on a separate two-orbital example.
