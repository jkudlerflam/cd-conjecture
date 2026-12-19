# Resolving the second-order energy of even interactions

**[Proved.]** Take $X,V,Y,W$ of [the even theorem](README.md)
and assume now
$$
 K=X+tV+t^2 Z+R_J,\qquad
              \|R_J\|\le C J |t|^{11/5},                     \tag{14}
$$
where $Z$ is a fixed bounded finite-range even spin density
summed over translations. The remainder can be arbitrary
subject to its norm bound. Use $p=|t|+1/J$. There is a
finite real number $B_2$ given below, and a spin unitary
$U$ commuting with translation, with the following bound
for every state. Measure $\mathcal E$ as in [(2)](README.md)
above the $Y$ vacuum in each mesh. Then
$$
 {1\over J}|\langle U K U^\dagger-Y-J t^2 B_2\rangle|
 \le C\left[
    p^{1/5}(\mathcal E+p^2)+p^{11/10}\sqrt{\mathcal E}
        \right].                                               \tag{15}
$$
This holds uniformly on sufficiently large rings for small
$p$. In particular the thermodynamic ground density, if
defined, is
$$
                e_K=e_Y+t^2 B_2+O(|t|^{11/5}).                \tag{16}
$$
Here $Y$ includes the full Wick quadratic change, including
any [logarithmic energy singularity](RESPONSE.md). The
result is uniform for bounded perturbations of fixed range
at fixed $X$. The lower-order comparison with an unspecified
$O(Jt^2)$ remainder by itself cannot resolve $B_2$.

## The scalar

Use the unrestricted free $X$ vacuum in one mesh and
extend the even densities to that twisted fermion space.
Let $\mu$ be the thermodynamic vacuum spectral measure
of $W$ per cell, omitting the vacuum, in excitation
energies $\omega$ of $X$. In finite volume this means
the squared matrix elements out of the vacuum divided
by $J$. Then
$$
       B_2=\Omega_X(Z)-\int_{0}^{\infty}{d\mu(\omega)\over\omega}.
                                                               \tag{17}
$$
For a translation sum, $\Omega_X$ denotes expectation per
cell. In particular the correction from the Wick terms
of degree at least four is nonpositive.

To verify existence, normal order the finite density in
the mesh sea. The change of contractions from the infinite
one is $O(1/J)$, hence every quadratic coefficient is
$O(1/J)$ and every scalar $O(J^{-2})$ for $W$. The
remaining contributions on the vacuum are pure creations
of degrees $d\ge4$. For each such degree a normalized
momentum tuple has amplitude at most $C J^{1-d/2}$
and must have total momentum zero modulo $2\pi$. This
uses the translation sum and the opposite mesh phases
cancel on even words. A bounded number of zero-mode
linear combinations can be expanded into their constituent
plane waves for this counting. At energy at most $b$
the first $d-1$ momenta have at most $C(Jb+1)$ choices
each, and the last is fixed. Counting species costs a
constant. The resulting mass per cell is
$O((b+1/J)^{d-1})$ and the quadratic mass is $O(J^{-2})$.
The measures are supported in a fixed compact interval.

For continuous functions of total energy the sums converge
by Riemann integration on the first $d-1$ momenta. One
can antisymmetrize the finite list of creation tensors,
then take the squared norm in the tensor product of
positive subspaces with the test function of the sum of
the one-particle energies applied there, dividing the
ordered sum by $d!$. For polynomial test functions this
uses only the smooth symbol and the positive projections,
continuous off the finitely many zero momenta in each
slot. The exceptional hyperplanes including the last slot
have measure zero. Polynomial approximation gives the
general case. Thus the limit is independent of mesh and
$\mu([0,b])\le C b^3$. In particular (17) converges,
with the contribution through $\rho$ bounded by $C\rho^2$.

Use [the frequency rotation](FREQUENCY.md) with cutoff
$\rho$, applied to $Y+tW+t^2 Z$. At $t=0$ its second
coefficient has bulk expectation
$$
  \Omega_X(Z_{\rho,X})=
   \Omega_X(Z)-\int {1-b(\omega/\rho)^2\over\omega}\,d\mu(\omega)
             =B_2+O(\rho^2).                                    \tag{18}
$$
Indeed evaluate the commutator in (12) in the vacuum.
The two opposite frequencies give the same negative
sign since $g_\rho$ is odd. At fixed cutoff the even
spin and twisted CAR calculations have the same local
limit, including if the unrestricted vacuum has the
wrong parity for the spin sector. This follows by the
interval truncations in (13). On a proper interval they
use identical even CAR polynomials, and the discarded
tail vanishes as the interval grows.
## The residual at low energy transfer

Write $r=p+\sqrt{\mathcal E}$. Uniformly in $0<\rho<1$,
$$
         J^{-1}|\langle W_<\rangle|
             \le C(\rho\sqrt{\mathcal E}+r^{6/5}).             \tag{19}
$$
Here $W_<$ uses $Y$ in the filter. Treat each parity
sector first. We may assume $r$ small by the norm bound.
On reordering at the $Y$ mesh vacuum use the estimate
$O(p\log(2/p))$ for changes of fixed-distance contractions.
Indeed sum $\min(1,C|t|/\mathrm{dist}(k,\{q\}))$ on
the mesh off the original zeros as in [the sea
comparison](README.md#changing-the-sea), with the inner
arcs and exact zero modes charged $O(p)$. At each
original Wick degree at least four the new scalar carries
at least two changes, and a quadratic coefficient at
least one. A quadratic Wick word has mean absolute
expectation $O(\sqrt r)$ using one annihilator on the
bra or ket and the excitation count $O(J r)$.
Thus these lower degrees fit $O(r^{6/5})$.

For higher degrees use the [field and frame bounds](README.md#a-local-estimate-with-three-energy-cutoffs).
They hold unchanged under any time evolution by $Y$,
since the mode occupations used in the bounds are
conserved. The integral of the absolute time kernel
of the low filter is bounded uniformly. In a mixed
word put the creators to the left and split each field
at energy $b=r^{3/5}$. The all-low term is bounded by
$C b^2$ from four norms. Otherwise move a high field
to its outside by anticommuting through fields of the
same type. There is a field of opposite type at the
other end. The averaged absolute expectation is at most
$$
              C\sqrt{\mathcal E/b}\,\sqrt r\le C r^{6/5}.
$$

For pure creation words the low filter permits restricting
**every** field to energies at most $\rho$, since the
transfer is their sum. This restriction is exact before
estimating the integral. For the first four fields group
by the highest energy dyadically down to size $p$. At
scale $b$ move the field in $(b/2,b]$ to the outside
and use the other three norms $O(\sqrt b)$ each. The
mean absolute expectation costs
$C\sqrt{\mathcal E/b}\, b^{3/2}=C b\sqrt{\mathcal E}$.
Summing gives $C\rho\sqrt{\mathcal E}$ and the remaining
piece costs $O(p^2)$. Pure annihilation is the adjoint
case. Averaging both seams proves (19) by concavity
in the excitation energy after separating powers of $p$.

## Choosing the cutoff

By [the local probe estimate](SEA.md) and (13), the
second-order expectation per cell differs from (17) by
at most
$$
 C\left(\rho^2+|t|\rho^{-4}+\rho^{-3}\sqrt r+
                                           \rho^{-5}/J\right).
$$
Use moment one for the linear support factor and moment
three for the cubic factor. The latter also covers terms
whose intervals wrap. Set $\rho=p^{1/10}$ and
$U=e^{tS}$. Combine (12), (18) and (19). The product
$|t|\rho\sqrt{\mathcal E}$ gives the last term in (15).
All remaining contributions are at most
$C p^{1/5}(p^2+\mathcal E)$, by first taking $r\le2p$
or otherwise using $r\le2\sqrt{\mathcal E}$ and $r\ge p$.
This proves (15). In the lower bound absorb the last
term into half the excitation energy at cost
$C p^{11/5}$. For an upper trial use a physical $Y$
ground state, adjusting the vacuum parity at cost
$O(p)$ total and using [the uniform mesh error](LIMITS.md#uniform-control-of-the-two-sea-energies).
Taking the thermodynamic limit gives (16).

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
