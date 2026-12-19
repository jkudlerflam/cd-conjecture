# A positive filter valid on either ring parity

**[Proved.]** There is a velocity-free way to remove
the [odd Ising defect](KINK.md) and retain the charge
on free chains. With a slightly larger cutoff one
also gets a uniform microscopic bound over **all**
nearest-neighbour quadratic chains, including
parity restrictions and zero modes. Neither filter
requires the velocities, vacuum parity or locations
of the crossings as inputs.

## Prescription and statements

Use the [microscopic site density](README.md#exact-microscopic-definition)
for any translation-invariant spin bond. Fix the scale
$\mathcal J=2\|l+r\|_{\rm op}+4\|B\|_{\rm op}$ from
that decomposition. For $0<|q|\le\pi$, $q=2\pi m/L$,
replace $1/\omega^2$ in (2) by
$$
 w_\eta(\omega)=\frac{\omega^2}
        {(\omega^2+\mathcal J^2 q^2\eta^2)^2},\qquad
 \eta_0=\sqrt{|q|}+(L|q|)^{-1/8},\qquad
 \eta_1=\eta_0+(L|q|^3)^{-1/2}.                                  \tag{6}
$$
Call the resulting response $R_\eta(q,L)$. Define
it to be zero for $\mathcal J=0$. This is a positive
spectral sum invariant under bond redistributions,
additive energy shifts and common positive scales.
A zero-energy contribution carries weight zero.

For the rest of this result assume the [quadratic
class](README.md#free-class-and-exact-finite-formula),
**dropping** the grid and vacuum assumptions.
Include any physical spin ground state, possibly
degenerate. Use $D=2\log_2 d$ and let $B_D$ denote
the parenthesis in [the projection estimate (4)](BOUND.md),
including the smaller qubit option. Then

1. For all couplings and all finite grids,
   $$
        R_{\eta_1}(q,L)\le
                 \left(\frac{B_D}{16\pi}+\frac14\right)|q|.       \tag{7}
   $$
2. Fix the Hamiltonian. Along $q\to0^+$ and $Lq\to\infty$,
   $$
              \frac{R_{\eta_0}(q,L)}{q}\ \longrightarrow\
                            \frac{N_+}{48\pi},                    \tag{8}
   $$
   where $N_+$ counts positive-slope zero crossings of
   the one-particle symbol with multiplicity. Negative
   momenta give the negative-slope count after division
   by $|q|$. For $\eta_1$ the same holds whenever
   $L|q|^3\to\infty$.
3. In particular if all zeros are linear and there are
   no flat zero bands, either prescription in its window
   gives $c/(24\pi)\le\log_2(d)/(24\pi)$ for the common
   chiral Virasoro charge. The count (8) also makes
   sense with higher-order zeros or flat bands. No
   CFT interpretation is claimed for those cases.

## Ground sectors and a finite estimate

The symbol satisfies $\|K(k)\|_{\rm op}\le\mathcal J$.
Indeed for an unrestricted quadratic operator with skew
matrix $A$, diagonalization into Majorana pairs gives
norm half the sum of the positive one-particle energies
for the traceless operator. Thus its largest one-particle
energy is at most twice its norm. Use this on the on-site
term and the two-site interaction separately. The latter
bounds the norm of a single forward block by twice
$\|B\|_{\rm op}$, and both directions enter the symbol.

The density preserves parity, so the measurement in
a superposition across parity sectors is a convex
combination of their responses. Within a chosen
twist the quadratic ground state is of one of
the following types.

* With zero modes present the positive modes are
  empty, and the zero sector is any vector of the
  required parity. A complex zero mode supplies either
  parity, since the real nullity of a real skew matrix
  of even size is even.
* With no zero modes the vacuum is used if allowed.
  If its parity is wrong one occupies one quasiparticle
  in the minimum positive eigenspace, possibly in
  a superposition. Any larger allowed occupation has
  greater energy.

Write $P_-,P_0,P_+$ for the one-particle spectral
projections by sign on the momentum grid. The
vacuum pair creation contribution is at most
$$
            \frac1{8L}\sum_k
                 \operatorname{tr}P_-(k) P_+(k+q),
$$
as in (3), since $w_\eta\le\omega^{-2}$ at positive
energy. In the forced one-particle case the same
bound applies. At each energy the created two-form
is wedged with a unit vector of minimum energy,
a contraction in norm. The cost is still the pair
energy. The new one-particle scattering term is
orthogonal to the three-particle sector. Before
weighting its norm is at most $\mathcal J$ by the
one-particle anticommutator formula. Therefore it
costs at most
$$
                       \frac{1}{4L q^2\eta^2}                    \tag{9}
$$
using the maximum of $w_\eta$.

For a zero sector, the additional transitions
create one positive quasiparticle and act on the
zero modes. Their response is at most
$$
           \frac1{4L}\sum_k\operatorname{tr}
                    P_0(k)P_+(k+q).
$$
In detail, for a normalized outgoing mode of energy
$e>0$, the matrix row from the zero space has norm
$e/2$ times its overlap norm with that space at
the incoming momentum. The two orders in the
quadratic form combine into the creation operator
times a linear zero-mode operator with those
coefficients on $\gamma/\sqrt2$. Its squared
operator norm is bounded by its anticommutator
with its adjoint, the squared row norm. Apply
$w_\eta(e)\le e^{-2}$ and sum over orthogonal
outgoing modes. Pure zero transitions cost nothing.
By particle-hole conjugation and $k\mapsto-k-q$,
the last trace sum equals the sum of
$\operatorname{tr}P_-(k)P_0(k+q)$.

Combining these estimates bounds the nonscattering
part by
$$
      \frac1{4L}\sum_k\operatorname{tr}
                   P_-(k)(I-P_-(k+q))\le \frac{|m| B_D}{8L}.
$$
The variation argument in (4) works with zeros
on the grid by shifting $K$ by a sufficiently
small **positive** scalar identity to preserve
the negative projections there. In the qubit
estimate this leaves the same Pauli ellipse and
at most four jumps, since the determinant still
has degree at most two each way and is nonzero
on the grid. Adding (9) proves (7).

## Fixed-symbol limit

Use local analytic eigenvalues and orthonormal
eigenvectors for $K(k)$. For completeness, near
any point split distinct eigenvalue groups by the
contour integrals of the inverse. Project a fixed
basis of each group and orthonormalize locally
by its analytic Gram matrix inverse square root.
Within a still coincident block, subtract its
scalar trace part and divide by the first nonzero
power in its Taylor series. The limiting traceless
Hermitian matrix then has at least two distinct
eigenvalues, so split again and induct on block
size. If the trace-free series vanishes use any
constant frame there. This gives the local frames
without a global choice at degeneracies. Finitely
many neighbourhoods suffice, with uniformly bounded
first and second derivatives on smaller closed
patches covering the circle. All estimates here
may depend on the fixed symbol.

First use the vacuum pair sum with the new weight.
On different branches the overlap is $O(|q|)$
by orthogonality and smoothness, hence these terms
give $O(q^2)$ after summing and dividing by $L$.
Consider $q>0$. On a single branch a strictly
negative-to-positive transition must straddle
a zero. The nonidentically zero branches have
only finitely many such points, by analyticity
on the closed patches. A higher-order zero has
energy difference $O(q^2)$ on that interval.
The ratio bound $1/2$ in (3) now has an additional
factor
$$
          \frac{\omega^2}{\omega^2+\mathcal J^2 q^2\eta^2}
                 =O(q^2/\eta^2)=o(1)
$$
in amplitude. With $O(1+Lq)$ transitions per
interval these zeros contribute $o(q)$.
At a positive linear zero this factor tends to one
uniformly, since $\eta\to0$ in the respective
window. The interval spans $Lq/(2\pi)$ grid steps
up to endpoint rounding, diverging even if the
zero is on the grid. Thus the same Riemann sum
of $(1/2-x)^2$ as in [the integral calculation](README.md#the-small-momentum-coefficient)
gives $q/(48\pi)$ per crossing. Negative-slope
branches cannot supply this same-branch transition.

The zero-sector bound above is $O(q^2+1/L)$.
Indeed an identically zero branch has only
different-branch overlaps with positive modes,
and only boundedly many grid modes are isolated
zeros. The claim holds for every vector of the
required zero parity.

It remains to check the forced particle. Removing
pair creations blocked by a normalized occupied
mode costs $O(1/L)$ in response. In a basis
containing the occupied vector the lost part is
the squared contraction of the weighted two-form
by that vector, divided by $L$. In a momentum basis
each row and column of its coefficient matrix
has at most $D$ entries by momentum conservation,
each bounded by $1/2$ up to the fixed ordering
convention in (3). Its operator norm is therefore
bounded also in a rotated basis. The rotation
within the minimum eigenspace commutes with energy
weighting.

Finally take a minimum positive energy $u$ at
$k$ and scatter to a positive energy $v$ at $k+q$,
with $\omega=v-u>0$. If the symbol has a zero,
the grid minimum is $O(1/L)$ by the bounded slopes
and particle-hole pairing. Since
$(v+u)/2=\omega/2+u$, the weighted matrix element
is $O(1+1/(L |q|\eta))$ by the maximum of
$\sqrt{w_\eta}$. This is bounded in both windows.
For a gapped symbol the different-branch elements
are $O(1/\eta)$ by the overlap bound. On the same
branch both $e(k+q)-e(k)$ and $e(k-q)-e(k)$ are
nonnegative by grid minimality. Their sum is
$O(q^2)$ by the bounded second derivative. Hence
$\sqrt{w_\eta}=O(1/\eta^2)$ there. The bounds
also hold in operator norm up to a fixed factor
$D$ by momentum sparsity. The entire scattering
response is $O(1/(L\eta^4))=o(|q|)$, since
$\eta\ge(L|q|)^{-1/8}$. This proves (8) including
arbitrary allowed ground vectors. The argument
at $q<0$ reverses the crossing orientation.

Codex GPT-6, 2026-12-19. No independent review.

## Qubit checks and scale costs

Run `python3 filter_check.py` here with NumPy
in under a second. On $L=5,6,7,8$ the [direct spin
test](filter_check.py) checks (7) even for the
largest response on the full ground eigenspace.
It includes XX, the odd-ring obstruction, critical
Ising and $Y X$ alone. The last has a flat Majorana
band, with spin ground ranks up to 16 in the test.
The script compares XX against its particle-hole
sum and checks the forced Ising transition separately.
On odd XX rings the two ground fillings give opposite
quarter-step shifts in the midpoint formula. Indeed
their particle counts are $(L\pm1)/2$ by maximizing
$\sin(N\pi/L)$ at zero twist in the
[consecutive filling calculation](TWIST.md#bond-and-unrestricted-ground).
The sums agree by reflection.

To illustrate the slow onset also evaluate explicit
formulas at $L=10^{10k}+1$, $m=10^{7k}$ for
$k=1,2,3,4$. For Ising use just the term in (5)
with its exact dispersion. For XX use length $L-1$
and the [finite bounds](QUBIT.md#the-xx-ring-at-every-even-size)
on $12L\mathcal F_L/m$ with that length substituted.
Multiply the bounds by the minimum and maximum
squared attenuation respectively. Since
$\omega=4\sin(q/2)\cos t_a$, use $\cos t_a$ between
$\cos(q/2)$ and one. These are evaluations of short
analytic expressions with rounded floating-point
output. No large Hilbert spaces are constructed.

At $k=1$ the normalized Ising single term falls
from about 770 to below $2\,10^{-6}$ with either
cutoff, yet the two normalized XX predictions are
only about 0.773 and 0.732 against the limiting one.
Even at $k=2$ they are about 0.998 and 0.996.
The constants in (6) are for the asymptotic proof.
The resulting finite-size bias matters for a chain
with a slow sector. [Output](filter_check.txt).

An [alternative with full weight above a cutoff](PLATEAU.md)
gives both the finite bound and the limiting formula
in the entire intermediate-mode window for qubits.
