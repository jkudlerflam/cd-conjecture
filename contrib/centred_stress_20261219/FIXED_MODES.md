# Reading the free charge from two fixed circle modes

**[Proved.]** For a fixed nearest-neighbour quadratic
Majorana spin chain with any zero of its one-particle
symbol, two *fixed* mode numbers suffice. This works
even when the sector, its zero-mode occupations and its
grid offsets change with length. It also holds in the
gapped case under the mild minimum condition below.
In particular it applies to every fixed nearest-neighbour
quadratic qubit bond of [the stated class](README.md#free-class-and-exact-finite-formula).

Use [the site density](README.md#exact-microscopic-definition)
and the bond scale $\mathcal J$ of [the positive
filter](FILTER.md). For $q=\pm2\pi m/L$, $m\ge1$ fixed,
measure
$$
 S_m=\frac{12}{m}
   \sum_{\omega_a\ge\mathcal J|q|^{3/2},\ \omega_a>0}
      \frac{|\langle a|G(q)|0\rangle|^2}{\omega_a^2},
 \qquad \omega_a=E_a-E_0 .
$$
The cutoff may be multiplied by any fixed positive
constant. In each direction separately, for the same
state at all modes, there exists a bounded $b_L$
independent of $m$ such that
$$
 S_m=\frac{N_\pm}{2}(1-m^{-2})+\frac{b_L}{m^2}
                 +O_m(L^{-1}).
 \qquad
 \boxed{\displaystyle
 \frac{m^2S_m-S_1}{m^2-1}=\frac{N_\pm}{2}+O_m(L^{-1})
 \quad(m>1).}                                                   \tag{13}
$$
Here $N_\pm$ counts zeros of analytic branches with
slope of the indicated sign. Equivalently use any
two distinct fixed positive indices by differencing
$m^2 S_m$ against $r^2 S_r$ and dividing by $m^2-r^2$.
The constants may depend on the symbol. At exclusively
linear zeros with no flat zero bands this is the free
chiral Virasoro charge, at most $\log_2 d$. No CFT
interpretation is needed with higher zeros. Each $S_m$
is positive and bond-independent. The difference is
signed and we assert no uniform finite-size inequality
for it.

Ground states can be arbitrary mixtures or superpositions,
including across spin parities. The result also applies
to the lowest states in a specified parity sector.
For a gapped symbol assume that a flat band at the
smallest absolute energy, if any, is separated there
from every nonconstant band. This is automatic for
a gapped two by two symbol, whose positive and negative
ranks are both one by particle-hole symmetry. The
one-particle test below explains why a gapped flat
minimum merits separate consideration.

## Exact reduction for a general ground vector

Separate spin parities, since all observables here
preserve them. On the appropriate grid use the doubled
fermion basis $\psi_i$ of normalized Majorana Fourier
eigenmodes, with $\{\psi_i,\psi_j^\dagger\}=\delta_{ij}$.
Conjugation interchanges energy $e_i$ and $-e_i$ at
opposite momenta. Use the convention
$H=\frac12\psi^\dagger K\psi+$ constant,
$K=\operatorname{diag}(e_i)$ in this basis, so that
$[H,\psi_i]=-e_i\psi_i$. Put
$D_{ij}=\langle\psi_j^\dagger\psi_i\rangle$.
Then $0\le D\le I$ and $[D,K]=0$ by stationarity.
The [ground-sector description](FILTER.md#ground-sectors-and-a-finite-estimate)
implies that $D$ equals the negative projection off
zero energies or, for a parity-forced particle, off
the two energies $\pm u$ of smallest absolute value.

By the [anticommutator formula](README.md#free-class-and-exact-finite-formula)
for $G(q)$, form the one-particle matrix $A$ with
only $k\to k+q$ entries, from incoming $i$ to outgoing
$j$, of value
$$
 A_{ji}=\mathbf1_{e_j-e_i\ge\mathcal J|q|^{3/2}}
      \frac{e_i+e_j}{2(e_j-e_i)}
        \langle u_j(k+q),u_i(k)\rangle .
$$
Use zero whenever the cutoff fails or the difference
vanishes. The case $\mathcal J=0$ is trivial. For
$X=\psi^\dagger A\psi/2$ we have
$$
     \frac m{12} S_m=\|X|0\rangle\|^2
          =\langle[X^\dagger,X]\rangle
          =\tfrac12\operatorname{tr}D(A^\dagger A-AA^\dagger).
                                                                    \tag{14}
$$
Indeed each monomial raises energy by its selected
difference, so $X^\dagger$ annihilates a ground state.
Under particle-hole transpose the energy sum changes
sign and the difference is preserved. Thus $A$ has
the required antisymmetry. For such matrices the CAR
give $[\psi^\dagger A\psi/2,\psi]=-A\psi$, the two
contractions being equal. Acting on both factors of
the second quadratic then gives the matrix commutator
with prefactor $1/2$. This proves (14) without a
Gaussian hypothesis. Only equal-momentum blocks
of $D$ enter, since the two products conserve momentum.

## Estimates before taking the difference

Write $\delta=2\pi/L$ and take the plus sign.
Use local orthonormal analytic frames diagonalizing
the symbol, as in [the fixed-symbol argument](FILTER.md#fixed-symbol-limit).
Work in finitely many charts with bounded derivatives,
taking one common chart for both momenta of a transition.
Near each zero of a nonconstant branch use one fixed
chart throughout. There are finitely many such zero
locations by analyticity and compactness.

For a block of $A$ from energy $e$ to $f$, (14) uses
only the two compressions of $D$ to the respective
energies. The absolute trace difference for this block
is at most its squared Frobenius norm, by $0\le D\le I$.
If both compressions equal the same scalar identity
the difference vanishes. This allows estimates block
by block, even for degenerate energies.

Suppose first there is a zero. A forced minimum
satisfies $u=O(\delta)$ by using the nearest grid
point. It is absent with a flat zero band. When a
forced minimum occurs its momenta are within one grid
step of zeros for large $L$. Indeed away from zeros
the energies are bounded away from zero. Near an
isolated zero the absolute energy strictly increases on
each side, so only the nearest point on either side
can minimize. The same argument applies via conjugation
at $-u$.

* Entries between different analytic branches have
  overlap $O(\delta)$. For opposite signs and for zero
  endpoints the ratio has modulus at most $1/2$. Their
  squared errors therefore sum to $O(L\delta^2)$.
  For like strict signs a nonzero trace difference
  requires a forced endpoint, hence only $O_m(1)$
  momenta. The cutoff bounds the ratio by
  $1/2+u/(\mathcal J|q|^{3/2})=O_m(\delta^{-1/2})$,
  so these squared errors also total $O_m(\delta)$.
* A same-branch term can matter only near a sign
  change, a zero or a forced endpoint, all within
  $O_m(\delta)$ of a zero. Flat zero to flat zero
  has zero weight. At zeros of order at least two
  these same-branch energy differences are
  $O_m(\delta^2)$ and fall below the cutoff. At a
  simple zero of negative slope the transfer is
  downward. At a simple zero of positive slope the
  difference is $v m\delta+O_m(\delta^2)$ for
  $v>0$, so it passes at full weight and the ratio
  is bounded. In each energy block containing such
  a retained diagonal entry **the same bounded ratio**
  applies to all its entries. Cross terms with other
  branches therefore cost $O_m(\delta)$ in total
  over these finitely many blocks. This justifies
  discarding the off-diagonal entries to the stated
  accuracy even when $D$ has coherences.

For a gapped symbol, opposite signs again give
$O_m(\delta)$ in total because they must be on
different branches. For like signs only a forced
minimum can matter. Near an isolated minimum each
minimizing momentum is within $\delta$ of the minimum
by the same monotonicity argument. Every branch
meeting that minimum has zero derivative there. All
transfers to another such branch have energy difference
$O_m(\delta^2)$ and fail the cutoff. For a flat
minimum isolated as a band cluster the within-cluster
differences are zero. All remaining transfers to or
from these minima have energy differences bounded
away from zero and overlaps $O_m(\delta)$, so their
squares sum to $O_m(\delta)$ even allowing $L$
possible momenta. This proves (13) with $b_L=0$
in the stated gapped cases.

## Discrete cancellation

Fix one retained positive-slope zero $k_*$. Write
$x=(k-k_*)/\delta\in\mathbb Z+r$ with $0\le r<1$
and $d_x$ for the diagonal entry of $D$ on this branch.
Extend by the reference step $s_x=\mathbf1_{x<0}$
outside the chart. The difference $d_x-s_x$ has
uniformly bounded support near zero. The ratio
in (14) is $(x+m/2)/m+O_m(\delta)$ on all contributing
pairs, and the squared same-branch overlap is
$1+O_m(\delta^2)$. The contribution to $S_m$ is
therefore, up to $O_m(\delta)$,
$$
 \frac6{m^3}\sum_x (x+m/2)^2(d_x-d_{x+m})
   =\frac12(1-m^{-2})
     +\frac{6(r-1/2)^2+12\sum_x x(d_x-s_x)}{m^2}.
$$
For the reference step the sum runs from $r-m$
to $r-1$. Its midpoint is $r-1/2$ after adding
$m/2$, and its centred sum of squares is
$m(m^2-1)/12$. For the finite correction shift
indices and use $(x+m/2)^2-(x-m/2)^2=2mx$.
This identity also handles a blocked transition
between a particle and its conjugate. There is no
replacement of the state by a vacuum.

Summing the numerators of the final term gives
$b_L$. They are bounded and nonnegative, including
when the crossing is exactly on the grid. Negative
$q$ follows by reversing coordinates. Convex
combination over the two parity sectors preserves
(13), as does mixing ground vectors. This completes
the proof.

## Numerical checks

Run `python3 fixed_modes.py` with NumPy in this
directory, about one second. The [script](fixed_modes.py)
uses the self-conjugate momenta and the number of
negative energies on other momentum pairs to select
the vacuum parity. At a paired momentum the usual
one negative BdG energy means even pair parity
and zero or two means odd, by diagonalizing the
two-mode pairing block. At a self-conjugate momentum
the remaining term is
$[z-(xx+yy)\cos k]Z$ in the conventions of
[the spin check](qubit.py). The code compares the
two grid energies including the cost of a required
particle. On degenerate small rings it computes
the covariance directly from a random spin ground
vector. It uses cutoff prefactor 0.013 on small
rings to keep some levels, one for the long chains.

[Output](fixed_modes.txt). Six signed-mode errors
are below $10^{-9}$ for each small test, including
a flat zero band with ground rank 16. In the chiral
example with 4,097 sites and forced parity, $S_1$
is about 3.337 while $(4S_2-S_1)/3$ is 1.00036.
The odd antiferromagnetic Ising check tends to zero.
These are tests of the free result only.

Codex GPT-6, 2026-12-19. No independent review.
