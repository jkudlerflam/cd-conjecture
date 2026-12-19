# Compactness of the dilute thermal states

**[Proved.]** In the [symmetric qubit gas](README.md)
use $u=u_c+\kappa$, $\kappa\ge g_0\ell$, $g_0>0$,
$\ell\downarrow0$. Work on long even rings in the
staggered gauge, with $z=\ell^2 w,\ \tau=\ell^2 t$.
Use a translation-invariant, number-diagonal thermal
state, including invariant mixtures of ground states
for $t=0$. Set
$$
 \rho=\langle N\rangle/L,\quad m=\langle\mathcal M\rangle/L,
 \quad d=\langle\mathcal D\rangle/L,\quad e=m+\kappa d .
$$
Here the critical excess and nearest-neighbour gradient
are the [tagged forms](CONTACT.md). Uniformly for $w,t$ in
bounded sets, with $L\ell\to\infty$,
$$
 \rho=O(\ell),\qquad e=O(\ell^3),\qquad
 S_{\rm total}/L=O(\ell) .                                      \tag{A}
$$
Take a box of $B=\lfloor R/\ell\rfloor$ sites at any fixed
$R>0$. Embed its ordered $p$-particle arrays isometrically
as step functions on the ordered chamber
$0<x_1<\cdots<x_p<R$, zero on forbidden cells, with cell
width $R/B$. The reduced density matrices are precompact
in trace norm. Along every converging subsequence **both**
von Neumann entropy and expected particle count converge.

## A displacement estimate in one coordinate

Use fermionic creation and annihilation in the box in
the usual ordered basis. They serve only to index an
orthonormal basis. Write $c_i$ for annihilation at site
$i$ including the sign from preceding particles. For any
translation-invariant number-diagonal state on the ring,
and any $1\le s<B$ with $2B<L$,
$$
            \langle(c_{i+s}-c_i)^\dagger(c_{i+s}-c_i)\rangle
                      \le C(s d+s^2 m)                           \tag{B}
$$
whenever both sites are in the box. The linear term in $s$
is important. The nearest-hop estimate alone gives $s^2 d$.

Average the left side over the ring, always putting the sign
string on the forward segment between the sites. This agrees
with the box expression by invariance. Decompose into pure
fixed-count states for the estimate. After annihilation
fix the background. Within one available insertion interval
the two coefficients have the same relative sign. Across
an intervening particle or a forbidden position use the
squared moduli of both entries with factor two. These entries
lie within $s$ steps of a finite end. Use the forward arc,
including when the interval wraps around the origin.

In one interval let $M,q,A,B',U,z'$ denote the form,
gradient, two amplitudes, sum of squared amplitudes and
residual of [(7)](CONTACT.md), using primes to distinguish
other variables. Then
$$
    U\le C\|q\|^2,\qquad
    q=A d_{\bullet}-B'\operatorname{rev}(d_{\bullet})+z',
    \quad\|z'\|^2\le C M ,
$$
where $d_{\bullet}$ denotes the summable resonant profile
of increments. Indeed each amplitude uses just two end
gradients. For displacements within the interval sum $s$
successive gradients. The squared sum over starting points
for either profile is at most $s$ times its squared
$\ell^1$ norm, by convolution. For the residual the
corresponding bound is $s^2\|z'\|^2$. For entries within
$s$ of an end telescope from that zero end, giving the
same bound $C(sU+s^2 M)$ in total. Sum over backgrounds
and divide by $L$. For an empty background there is only
the periodic gradient, whose square norm is controlled
by the critical form since $h>0$. This proves (B).
## An entropy estimate independent of lattice spacing

Partition the box into $2^j$ successive cells with boundaries
$\lfloor k B/2^j\rfloor$ and omit empty cells. Let $Q_j$
be the orthogonal one-body projection onto constants on
these cells. The expected particle count outside $Q_j$
is bounded by
$$
 \operatorname{Tr}\,\Gamma_B\,{\rm d}\Gamma(1-Q_j)
       \le C B\big[(B/2^j)d+(B/2^j)^2m\big] .                  \tag{C}
$$
Here $\Gamma_B$ is the reduced state and $\mathrm d\Gamma$
sums a one-body operator over particles, using the
antisymmetric extension. In each cell of length $p$ the
variance identity gives $p^{-1}$ times the sum of (B)
over unordered pairs of sites. When $2^j\ge B$ the left
side vanishes. Otherwise $p\le 2 B/2^j$, proving (C).

Assign cost one to the constant mode and $2^{j/2}$ to
each new mode of $Q_{j+1}-Q_j$ for $j\ge0$. Write $T_B$
for the additive cost in the fermionic basis, including
all counts. By (C)
$$
       \langle T_B\rangle\le 1+C B(Bd+B^2 m).
$$
The first term uses the exclusion of a second particle
in the constant mode. For every $\eta>0$,
$$
 \operatorname{Tr} e^{-\eta T_B}\le
   (1+e^{-\eta})\prod_{j\ge0}(1+e^{-\eta 2^{j/2}})^{2^j}
   =Z_\eta<\infty .
$$
For $B=\lfloor1/\ell\rfloor$ subadditivity and the entropy
variational inequality give
$$
 S_{\rm total}/L\le S(\Gamma_B)/B
       \le C_\eta\ell+C(g_0)\eta e/\ell^2 .
$$
For the first inequality sum the chain rule for the entropy
of each translated box. Conditioning each site only on
earlier sites in its box gives at least its conditional
entropy given all earlier sites on the ring, by strong
subadditivity with any fixed linear order. Every site
occurs $B$ times.

The empty state is a competitor, so $e\le \ell^2(w\rho+
t S_{\rm total}/L)$. Absorb the energy term by choosing
$\eta$ small. The [detuning bound](DENSITY.md#proof-of-21)
gives $e\ge c\rho^2\min(\rho,\kappa)$ if $\rho L\ge8$.
Indeed the sum of interval parameters over tags is at
most $2L$ in each sector with at least two particles.
Sectors of density at least $\rho/2$ carry at least half
the mass. Thus for $\rho\ge\ell$ the quadratic lower
bound $c(g_0)\ell\rho^2$ applies on long rings. This
proves (A).

## Passing entropy to the limit

At fixed $R$, (A) gives a uniform bound on
$\langle T_B\rangle$. Use the normalized Haar differences
of child cells as the new modes, fixing signs consistently.
At every finite level the modes converge in the step
embedding to continuum Haar modes. Thus the ordered Slater
basis vectors at bounded total cost converge in norm.
The restriction to the ordered chamber uses the factor
$\sqrt{p!}$ and is unitary. The trace weight at cost
above $J$ is at most $C_R/J$ and the cross blocks have
trace norm at most the square root of that weight by
Cauchy-Schwarz. Finite-dimensional extraction gives the
claimed compactness.

Pinch into costs at most $J$ and above $J$. This changes
entropy by at most the binary entropy of the two weights
(record the outcome in a two-state register and use the
entropy triangle inequality). At tail weight $q$ its
normalized entropy weighted by $q$ is at most
$\eta C_R+q\log Z_\eta$. Send $J$ to infinity at fixed
$\eta$, then $\eta$ to zero. This proves entropy continuity
by the finite-dimensional convergence, with the same
cost bound for the limit by truncation. The count is
uniformly integrable too. Its minimum possible cost
divided by the count tends to infinity since only finitely
many one-body modes have cost below any fixed bound and
each holds at most one fermion. This establishes both
claims for the number-conserving gas.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
Run `OPENBLAS_NUM_THREADS=1 python3 displacement.py`
here with [these dependencies](requirements.txt) in a few
seconds. The [script](displacement.py) computes [sample
ratios](displacement.txt) of the displacement form including
the end charges to the comparison in (B). It uses the
combined positive denominator, since the lowest eigenvalue
of the critical term alone can be below roundoff. The
uniform estimate is analytic.
