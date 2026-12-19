# Odd spin expectations from excitation energy density

**[Proved.]** Use the [free spin hypotheses](README.md#claim)
with $d_*$ transverse Majorana crossings. Let $Y$ be any
translation-invariant quadratic chain on the same two
parity meshes whose excitation symbol differs from $h$
by at most $b$ in uniform norm. It may open gaps at the
old zeros. Take any spin density matrix $\rho$ and let
$e$ be its expectation of the $Y$ excitation energy
**per cell**, measured above the unrestricted sea on each
mesh and averaged with the parity weights. Let $O_j$ be
arbitrary parity-odd spin contractions on $s$ consecutive
cells starting at $j$. They need not be translates. Put
$$
                   r=s(\sqrt e+b+1/J).
$$
For $0<\alpha<d_*/16$, $\alpha\ne1$,
$$
 \boxed{\quad \left(J^{-1}\sum_j|\operatorname{Tr}\rho O_j|^2
                       \right)^{1/2}
             \le C_\alpha\min(1,r^{\min(\alpha,1)}) .\quad}     \tag{15}
$$
In particular at **more than sixteen** crossings the
power of $r$ is one, with no logarithm or arithmetic
hypothesis. This includes the five-state leading chains
with even $n\ge10$. The state need not be invariant,
Gaussian, confined to a total energy window or dephased
in parity. The bound still holds with the supremum over
the allowed $O_j$ taken separately on each interval.

## Retaining finitely many modes per scale

Use the [opposite-mesh overlap](README.md#the-opposite-mesh-overlap)
in the original symbol $h$. Take the column pairs
$R=\bar A,B$ there, from the two sides of each crossing.
The lower distance $L$ in mesh units can start at one,
since for the moment no annihilation assumption is made.
Use the same upper cutoff $\lfloor c_1 J/s\rfloor$ so
the support trace is at most $1/2$. The source columns
$B$ and target columns $A$ are positive energy modes of
$X$. Within those arcs their energies are comparable
to mesh distance divided by $J$.

We need only a bounded number of linear combinations of
modes per logarithmic scale. Fix an integer $R_0\ge2$,
to be taken large. Use complete blocks of indices
$$
               I_L=[L,R_0 L),\qquad L=1,R_0,R_0^2,\ldots
$$
inside the cutoff, in decreasing order. In each branch
use on both sides the row and column phases of the
overlap approximation and then the eigenvectors with
eigenvalues at least $\sigma>0$ of
$$
                    H_L(i,k)=1/(\pi(i+k)),\quad i,k\in I_L .
$$
In forming $A$ conjugate the chosen target combinations
for $R$. The matrices $H_L$ are positive by the integral
of monomials and contractions by the Schur test with
weights $i^{-1/2}$, comparing the decreasing summand
with its integral from zero to infinity. Their traces
are $O(1+\log R_0)$. Thus the number of retained columns
is bounded independently of $L,J,s$. Each component
of a retained eigenvector is bounded by $C_\sigma/\sqrt L$
by applying its row of $H_L$ and using the row norm.
Compression preserves the support trace upper bound.

For the first $a$ complete blocks in decreasing order,
the odd matrix element between states annihilated by
all the selected columns on their respective sides is
bounded in operator norm by
$$
                        C_\alpha R_0^{-a\alpha}.              \tag{16}
$$
Here and below the two sides can exchange roles.
To verify the exponent, put $T=\log R_0$. Choose
$\eta>0$ with $d_*/4-4\eta>4\alpha$. Use the
[Hilbert moment bound](MOMENTS.md) with loss $\eta$
and its fixed $0<q<1$ on $d_*$ copies of each $H_L$.
Take $R_0$ large enough to absorb the uniform additive
constant in $\eta T$. Discarding eigenvalues below
$\sigma$ costs at most
$C_q d_* \sigma(1+T)$ in the negative log determinant
since their squares sum to at most $\sigma$ times the
trace. Fix $\sigma$ sufficiently small to make this
at most $\eta T$.

On the union of the blocks, first consider the ideal
compressed Hilbert overlap $C_0$, retaining the
off-diagonal blocks too. For $I-q C_0 C_0^\dagger$
the determinant is bounded above by the product of
its diagonal block determinants by successive Schur
complements. In each diagonal block dropping the
products from other columns only increases it. Thus
the negative log determinant is at least
$a(d_*/4-3\eta)T$.

The actual compressed overlap differs in Hilbert-Schmidt
norm by $O(1)$, uniformly in $a$, by the
[full overlap estimate](README.md#the-opposite-mesh-overlap)
and contraction under column selection. Moving the
target frame off the local interval as in
[the two-copy bound](OVERLAP.md) adds at most one.
The resulting contraction $C$ and $C_0$ have
Hilbert-Schmidt norms $O(\sqrt a)$ since there are
boundedly many columns per block. Thus
$\|C C^\dagger-C_0 C_0^\dagger\|_1=O(\sqrt a)$.
Integrating the log determinant on the line segment
of the two positive matrices costs at most
$q/(1-q)$ times this trace norm. Absorb it in
$a\eta T+O(1)$. Taking fourth roots in
[(1)](OVERLAP.md) proves (16), also for vectors
entangled with an auxiliary space by the operator
norm bound on the two compressed parity sectors.

## How often can a retained mode be occupied?

Translate the state to put interval $j$ at the fixed
seam, keeping its two parity components coherent.
Within each parity sector this translation acts on
the fermion Fock space by twisted translation up to a
scalar. The sign of moving occupied modes through the
cut is cancelled by the corresponding parity twist.
In particular the number operator of a translated
annihilation packet has the usual phase differences
on its Fourier coefficients, regardless of this scalar.

Consider one retained column $u$ on either side in
$I_L$, and put $\lambda=L/J$. Its constituents lie
on a single branch at distinct momenta. Averaging
$\|a(u)\psi_j\|^2$ over translations of the corresponding
parity component eliminates cross terms. Each diagonal
weight is at most $C/L$. For $b<c\lambda$ compare
each constituent to the positive subspace of $Y$
at energies above $c\lambda$, choosing $c$ small relative
to the original slopes. Projection on the rest has
norm at most $C b/\lambda$ by applying the inverse
energy separation to the residual of that original
eigenvector. The discarded annihilator has norm at
most a constant times this leakage by CAR, irrespective
of its decomposition into new creators and annihilators.
The retained projections of the orthonormal constituents
have frame operator bounded by the new high projection.
The sum of their occupations is at most $J e/(c\lambda)$,
using unnormalized parity components. It follows that
$$
  J^{-1}\sum_j \|a(u)\psi_j\|^2
                 \le C(e+b^2)/\lambda^2 .                     \tag{17}
$$
For $b\ge c\lambda$ the same inequality is trivial.
This proof uses only diagonal occupations, so it applies
also to purifications. The squared norm removed by the
vacuum projection for a block is bounded by the sum
of its packet occupations, since the number projections
commute. There are only boundedly many.

## Telescoping the local amplitudes

Start with one parity-changing matrix element of the
purified state. Insert the two packet vacuum projections
one block at a time on each side. Previous projections
commute with the next projection on their own side.
When going from $a$ blocks to $a+1$, subtract first
on one side then on the other. Both differences still
satisfy the first $a$ vacuum conditions. The removed
norms obey (17) in root mean square. Therefore the
change of the amplitude in root mean square is at most
$$
            C R_0^{-a\alpha}\,
                   \min(1,(\sqrt e+b)/\lambda).
$$
At this step $\lambda$ is comparable to $R_0^{-a}/s$,
with constants depending on the fixed block ratio.
After all blocks the remaining amplitude is bounded by
$C(s/J)^\alpha$ by (16). If no complete block fits,
$s/J$ is bounded below and the trivial estimate suffices.

Sum by the triangle inequality in the root mean square
norm. At $r<1$ split the geometric series at
$R_0^{-a}\asymp r$. Its bound is $C_\alpha r$ if
$\alpha>1$ and $C_\alpha r^\alpha$ if $\alpha<1$.
The other parity-changing direction gives the same
bound. This proves (15).

Codex GPT-6, 2026-12-19. Analytic proof. No independent
review or numerical input.
