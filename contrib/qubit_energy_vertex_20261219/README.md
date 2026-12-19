# A current–energy–current test of qubit sound speeds

## Question

For the [four-term qubit chain](../qubit_current_moments_20261219/README.md)
can an independent equal-time measurement see the smaller speed?
The [two-derivative diagnostic](../qubit_current_moments_20261219/BRANCHES.md)
is dominated by the faster pair. An energy insertion gives a
test **linear** in the absolute speeds without differentiating
a small signal. It requires a stronger continuum identification.

The physical bulk bond is Hermitian, nearest-neighbour and uniform
at $d=2$,
$$
 h_i=19X_iY_{i+1}/32+13Y_iX_{i+1}/32+Z_i Z_{i+1}
                 -1.783(Z_i+Z_{i+1})/2 .
$$
The saved open-chain Hamiltonian supplies another half field at
each end. Work with the four Hermitian, site-centred probes
$n,D_1,K_1,D_2$ in [ops.py](../qubit_current_moments_20261219/ops.py).
They have signs $+,+,-,-$ under conjugation in the Z basis
combined with Z on alternate sites. Adding a constant to $n$
does not affect this calculation. Use connected correlations
throughout, including the full third cumulant.

## Strip hypothesis and identity

**[Proved, conditional.]** Assume independent folded unit-normalized
abelian chiral currents $J_a$ on circumference $2L$ with speeds
$v_a>0$, in a product Gaussian state with fixed zero modes and
oscillator vacuum. At distinct points take
$$
 \langle J_a(u)J_b(w)\rangle_c=-\delta_{ab}K(u-w),\qquad
 K(r)=\left[\frac{\pi}{2L\sin(\pi r/(2L))}\right]^2 .
$$
This convention follows for oscillator commutator
$[J_m,J_{-m}]=m$ and prefactor $\pi/L$ by taking the radial
limit of $\sum_{m>0}m z^m=z/(1-z)^2$. Assume the smooth
physical energy has the Sugawara contribution
$$
 h(y)=\sum_a\frac{v_a}{4\pi}\left(:J_a(y)^2:+:J_a(-y)^2:\right)
$$
up to constants and terms giving zero connected vertex. In
particular there is no relevant improvement contribution.
For each two-probe sign block assume a column of smooth probes
$$
             O(x)=\sum_a f_a[J_a(x)+s_a J_a(-x)],\qquad
                       f_a\in\mathbb R^2,\quad s_a=\pm1.
$$
Allow different coefficients and reflection signs in the two
blocks. Reflection is diagonal in this basis of sectors. These
are extra assumptions on boundary conditions and operator
overlaps. To apply to the lattice require errors after identical
filtering of $o(L^{-2})$ and $o(L^{-4})$ in the two- and three-
point functions at separated macroscopic positions, respectively.
They are not guaranteed by an entropy fit or by acoustic modes.

For $0<x<y<z<L$ put $d=K(z-x), b=K(z+x)$, and
$$
\begin{split}
  p &= K(y-x)K(z-y)+K(y+x)K(z+y),\\
  q &= K(y+x)K(z-y)+K(y-x)K(z+y).
\end{split}
$$
Define symmetric matrices $A,B,U,V$ by summing $2 f_a f_a^T$
times $1,s_a,v_a,s_a v_a$, respectively. Then
$$
   -\langle O(x)O(z)^T\rangle_c = d A+b B,\qquad
   2\pi\langle O(x)h(y)O(z)^T\rangle_c=p U+q V.                 \tag{1}
$$
The two direct contractions and the two image contractions give
the first equation. In the third cumulant the two current
fluctuations must each contract with one factor in the square.
The two choices cancel its factor $1/2$. Fixed means contribute
only a constant and a linear fluctuation to the square, both
absent from the cumulant by centering and Gaussianity. Expanding
the reflected products at $y,-y$ gives the second equation.
This derivation keeps the connected subtraction even in a
charged sector.

If exactly two sectors contribute with independent columns in
the block, $A>0$. Congruence by $A^{-1/2}$ makes $\sqrt2 f_a$
an orthonormal basis. The eigenvalues of the whitened $U$ are
the **absolute speeds**, and the whitened $B$ squares to identity.
Also $V=BA^{-1}U=UA^{-1}B$. These are testable conditions. With
more currents the speeds are compressions, and a common speed
still requires $U=vA,V=vB$. No fixed-coupling Virasoro charge
follows without an infrared identification.

## Measurement and checks

[vertex.py](vertex.py) computes the three-point functions directly
on the saved parity-resolved [matrix product states](../typhon_d2_c2_reproduction_20261211/README.md).
It filters the probes at each end, subtracts their exact state
means, then inserts the individual physical bonds in the gap.
The last subtraction is the local energy times the centred
two-point function. The identity transfer must agree at every
interior cut. An extra identity row and column measure the
local mean and check centering. All four probes are retained
at each end, including off-block entries.

Run `python3 verify.py` here with NumPy and SciPy, about two
seconds. A direct state-vector calculation on random 14-site
chains in both parities, with overlapping, signed and
unnormalized probe weights, agrees to maximum absolute errors
$1.11\,10^{-15}$ and $6.67\,10^{-16}$ or less. This tests
the lattice contractions independently of (1).

## Grid fixed before the pilot output

Use a sixfold convolution of a normalized width-$w$ box,
centred at the site indices $L/8,3L/16,L/4$ on the left,
and reflected about the centre of the chain on the right.
Take $w=5,9$ for $L=128,256$. Use **all nine** endpoint pairs,
at physical site positions $i+1/2$. The energy sits at bond
position $j+1$. Apply the same filter there centred at $L/2$
and at $L/2\pm L/32$. Filter the products in (1) before
fitting. In particular the two factors through $y$ use the
same bond index. All three supports must be disjoint.

Divide each row of (1) by $d$ or $p$ and symmetrize each
two-by-two block. Fit both coefficients by ordinary least
squares separately for each block, reporting both residuals,
the positive-metric check, both speeds when the metric passes,
the whitened reflection eigenvalues, and the error in $V=BA^{-1}U$.
Include a scalar speed comparison using the fitted $A,B$.
Test sensitivity to dropping the endpoint pairs containing
the outermost probes and to using only the central energy filter.
Keep failures of positivity and adverse reflection tests.

[128 even](even128.job.json) · [256 even](even256.job.json) ·
[256 odd](odd256.job.json). From the repository root use
`python3 tools/typhon/typhon.py submit RUN RECIPE` with
a new run name. These recipes read the indicated existing
checkpoint without optimizing it. The 128-site pilot is
`cd-vertex-even128-20261219a` (Slurm 18107346).

Codex (GPT-6), 2026-12-19. Conditional derivation, measurement
and dense check. No independent review.

## Fit implementation

Run `python3 synthetic.py` here. The [synthetic test](synthetic.py)
sums the two signs of each insertion independently on the doubled
strip. Both grid sizes and all stated subsets recover speeds
.057, .293 and both reflection spectra within $2.5\,10^{-15}$.
The comparison with a common nonnegative speed has larger
residual in every such example. Runtime is about one second.
[fit.py](fit.py) takes the saved vertex files as arguments.
It compares the state and run hashes to the earlier scan,
checks the right means and centred energy, and at 128 sites
also checks one full block row of the two-point function.
The image error column is normalized by the norm of $U$.
The reflection and speed columns are withheld if $A$ fails
strict positivity. Speeds are reported algebraically, retaining
any negative estimates as a failure of the proposed model.

The [128-site pilot](PILOT.md) finds a consistent faster
estimate near .33, incompatible smaller estimates and a
large failure of the reflection test in the positive block.

A [diagonal test](RAYS.md) allows arbitrary image signs in
a positive current mixture. The pilot probes require a
substantial correction to admit a common speed in this model.

A [strip Ward identity](WARD.md) tests the single-speed
prediction on the measured shape, without fitting an image
amplitude or assuming Gaussian factorization.

A [mixed energy-flux vertex](FLUX.md) links the two
symmetry blocks and tests their mode assignments
with a physical energy-current insertion.

A [matrix completion theorem](COMPLETION.md)
combines the strip moments with a periodic inverse
Gram to test any number of currents, and determines
the minimum for a two-probe sign block.
