# A bond-independent positive stress response with a free-chain bound

## Claim and status

**[Proved.]** For any one-site translation-invariant
Hermitian nearest-neighbour spin chain there is a positive
inverse spectral moment $\mathcal F(q)$ invariant under
**every** telescoping change of the bond, even at finite
size. It is also invariant under energy shifts and common
positive rescalings. For the nearest-neighbour quadratic
Majorana class below, it obeys a dimension-only bound at
every nonzero ring momentum with a filled-sea ground state.
In the infinite-chain limit at regular linear crossings,
$$
       \lim_{q\to0}\frac{\mathcal F(q)}{|q|}
            =\frac{c}{24\pi}\le\frac{\log_2 d}{24\pi}.
                                                               \tag{1}
$$
Here $c=c_L=c_R$ is the free chiral Virasoro charge.
The class includes qubit chains with hopping, pairing,
a chemical potential and a chiral hopping phase. The
definition and the gauge invariance apply to interacting
qubit chains too. The bound and the identification of
the coefficient in (1) are open in that generality.

**[Proved obstruction.]** Without the filled-sea
condition a [twisted qubit ring](TWIST.md) has
unbounded finite-size response even after optimizing
the raw bond over all one-site gradients. This includes
a sequence of varying bonds with $1\ll Lq\ll L$.

A [two-mode formula](FIXED_MODES.md) recovers the
free charge from fixed circle modes, even for
parity-forced particles and varying grid offsets.

A [conditional current projection](QUOTIENT.md) cancels
derivative improvements and primary weights for
products of sectors with different speeds.

The [interacting qubit measurements](RING.md) give
full inverse moments and a separate field projection
at both $h=1.772$ and $1.783$. The [four-probe
test](CURRENTS.md) finds a large second response
eigenvalue at 1.783 and strong mode dependence.

## Exact microscopic definition

Let $h$ be the bond and $\tau$ the normalized one-site
trace. Resolve
$$
 h=a I+l\otimes I+I\otimes r+B
$$
where $a=\tau^{\otimes2}(h)$, $l,r$ are traceless,
and $B$ has both partial traces zero. This decomposition
is unique by taking partial traces. Put
$$
 g_j=(l+r)_j+\tfrac12(B_{j-1,j}+B_{j,j+1}),\qquad
 G(q)=\sum_j e^{iqj}g_j,\qquad
 \mathcal F_L(q)=\frac1L
     \| (H-E_0)^{-1}_{>0}G(q)|0\rangle\|^2 .                   \tag{2}
$$
The inverse is zero on the entire ground eigenspace.
Use a normalized ground state on a periodic ring
of $L\ge4$ sites and $q=2\pi m/L\ne0$ modulo $2\pi$.
This is a three-site *measurement* of a two-site
Hamiltonian, with no change to the dynamics.

For $h\mapsto h+A\otimes I-I\otimes A$ only $l,r$
change, by opposite traceless terms. Thus even $g_j$
is unchanged. In fact two bonds summing to the same
periodic Hamiltonian modulo a scalar have identical
$B$ and $l+r$, by orthogonality of the traceless
one-site and two-site tensor strings on distinct
supports. Equation (2) therefore depends only on
the Hamiltonian, state and site convention. A common
scale cancels against the inverse. This prescription
fixes the relative placement of **both** the site
field and interaction. Half sharing the field in
a bond and then Fourier transforming the bonds
would give a different finite-$q$ form factor.

## Free class and exact finite formula

Let $d=2^p$ with $D=2p$ Jordan–Wigner Majoranas
per site, $\{\gamma_a,\gamma_b\}=2\delta_{ab}$.
Use a real antisymmetric matrix $A$ in
$H=\frac i4\gamma^t A\gamma$ up to constants, with
on-site and nearest-site blocks only, translation
invariant in the bulk. For spin rings use the
periodic or antiperiodic twist appropriate to the
ground parity. Assume the one-particle Hermitian
symbol $K(k)$ of $iA$ is nonsingular at all momenta
of this grid and the filled negative-energy sea
is an allowed ground state. The assertions also
apply directly to fermions with the same chosen
twist. The measuring operator is even, so there
are no transitions to a different parity sector.

Use normalized eigenvectors $u_a(k)$ with energies
$e_a(k)$ and let $P(k)$ project onto the negative
energies. The exact positive sum is
$$
 \mathcal F_L(q)=\frac1{2L}
  \sum_{\substack{k,a,b\\e_a(k)<0<e_b(k+q)}}
   |\langle u_b(k+q),u_a(k)\rangle|^2
   \left(\frac{e_b(k+q)+e_a(k)}
                    {2[e_b(k+q)-e_a(k)]}\right)^2 .             \tag{3}
$$
Either sign of the Fourier convention works with
the corresponding momentum convention.

To see this, the on-site bilinears are traceless
on that site. Each intersite bilinear is traceless
on both sites, since each local factor is odd.
Thus the one-particle matrix for $G(q)$ is the
anticommutator of $iA$ with the diagonal site phase,
divided by two. The block between $k$ and $k+q$ is
$[K(k)+K(k+q)]/2$. Between the two eigenvectors it
gives the numerator of (3) times their overlap.
The excited component on the vacuum creates two
distinct quasiparticles of total energy
$e_b(k+q)-e_a(k)$. In detail, conjugation pairs a
negative eigenvector at $k$ with a positive one
at $-k$. In the Majorana expansion a normalized
positive eigenvector $u$ defines the annihilator
$u^\dagger\gamma/\sqrt2$. The two ordered creations
in the quadratic form carry opposite matrix entries
by antisymmetry, cancelling the factor $1/2$
left by the two $\sqrt2$ factors. Identical labels
give zero. The sum over all transitions counts
each unordered pair twice, giving the remaining
$1/2$ in (3).

## The small-momentum coefficient

Take the thermodynamic limit before $q\to0$,
using filled-sea grids. For fixed $q$ the summand
in (3) summed over the bands is bounded and continuous
except possibly when either momentum has a zero,
so the limit is the circle integral. In (1) assume
finitely many zero momenta with locally smooth
orthonormal eigenbranches and nonzero derivative
on every vanishing branch. The same smooth-frame
hypothesis is automatic for simple zeros by the
isolated eigenprojection. Coincident branches are
allowed under the stated hypothesis.

Take $q>0$. Away from fixed neighbourhoods of the
zeros the two projectors differ by $O(q)$ in norm
by the spectral gap there. The total squared overlap
from negative to positive is
$\operatorname{tr}P(k)(I-P(k+q))=O(q^2)$ there,
and the absolute energy ratio is at most $1/2$.
In the neighbourhoods, different branches have
overlap $O(q)$ and likewise give only $O(q^2)$.
A positive-slope branch at $k_*$ contributes on
$k=k_*-xq$ with $0<x<1$. There the squared overlap
tends to one and the ratio tends to $1/2-x$,
independently of the slope. A negative-slope branch
does not contribute in this direction. Thus each
positive crossing gives
$$
        \frac{q}{4\pi}\int_0^1(1/2-x)^2\,dx
                        +o(q)=\frac{q}{48\pi}+o(q).
$$
At negative $q$ count negative slopes. The ranks
balance around the circle, giving equal counts $N$.
One real chiral Majorana branch has charge $1/2$.
The particle-hole pairs at opposite momenta count
as two real branches, consistently with the factor
$1/2$ in (3). Hence $c=N/2$. Since $\det K$ is
a Laurent polynomial of degree at most $D$ each way,
there are at most $2D$ zeros counting multiplicities
unless it vanishes identically, excluded here.
This proves (1).

The [uniform finite-size estimate](BOUND.md) uses
only the degree-one matrix symbol and nonsingular
grid. It needs no lower bound on slopes or separations.
The [qubit check](QUBIT.md) also treats a fixed
circle mode and displays the difference between (2)
and the raw density response.

## Relation to the project

This addresses the second [open problem](../../README.md#open-problems)
and [the density ambiguity in the original inverse
moment](../../codex/work_C4_P1/P1_closed_book_report.md).
The choice (2) removes the literal freedom to redistribute
terms. Additional operators in an interacting scaling
limit may still contribute. Applying (1) to a free
reference with many active Majoranas uses the **reference**
site dimension in its bound. It gives no microscopic
bound on a chain from which that reference was obtained
by a projection or singular limit.

Codex GPT-6, 2026-12-19. Analytic argument and
numerical checks by the same author. No independent
review. Reproduction instructions are in the linked
[qubit example](QUBIT.md).

A [fixed Ising bond](KINK.md) gives a stronger
obstruction on incompatible odd rings. A single
forced defect makes even the optimized response
diverge for $1\ll m\ll L^{3/4}$, while its effect
at fixed nonzero momentum disappears in the
thermodynamic limit.

A [positive frequency filter](FILTER.md) restores
the charge formula at regular crossings on **every**
ground parity. Its larger-cutoff option has a
uniform microscopic bound for all quadratic
Majorana chains, including flat bands and
degenerate ground spaces.

The [real momentum bases](REAL.md) use two
antiunitary symmetries of the interacting ring.
They give an exact pairing check on all five
columns of the inverse Gram.
