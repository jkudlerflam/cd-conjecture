# Entropy outside the constant mode on growing qubit intervals

**[Proved, physical sites.]** Take the full critical
angular regime [of (29)](ANGULAR_SPIN.md), including
zero temperature, zero tilt and bounded $\epsilon^2/e$.
Use the moving gauge and translation-invariant equilibrium
with the thermodynamic limit first. Let
$$
 J=\lfloor R/\lambda\rfloor,\qquad
 B=\log(1/\lambda),\qquad 1\le R=o(B^{1/3}).
$$
Embed each **physical** site isometrically into a
bosonic mode by using its zero and one particle states.
In the interval split off the normalized constant
mode. Write $\Gamma_0,\Gamma_\perp$ for the marginals
on this mode and all orthogonal modes respectively.
Then
$$
       \langle N_\perp\rangle=o(1),\qquad
       S(\Gamma_\perp)=o(1),\qquad
       S(\Gamma_I)=S(\Gamma_0)+o(1).
$$
The expected orthogonal count is
$O(R^3/B+R\sqrt\lambda)$. The mode split is an
analysis of the physical state. The two-dimensional
local Hilbert space and the physical Hamiltonian
are unchanged.

In particular, for the physical count $N_I$,
$$
     S(\Gamma_I)\le H(N_I)+o(1)\le\log(1+R)+O(1).
$$
For the state averaged over number phase one has
equality to $H(N_I)+o(1)$ throughout. This order
of limits allows $R$ to diverge along with the
microscopic scaling. It needs no rate of local
Poisson convergence.

## Transporting the annihilation vectors

Apply the penalty rotations, failure erasure and two
source rotations of [the physical comparison](DRESS_STATES.md#return-to-the-actual-qubits).
Keep the failure pattern as an auxiliary register,
so this is an isometry $V$ on a purification $\psi$.
Stop **before** the quartet rotation. With $b_j$
the site annihilation in the moving gauge,
$$
        \|V b_j\psi-b_j V\psi\|\le C(|\epsilon|+\sqrt f)
$$
where $f=o(\epsilon^2e^2)$ is the failure probability
per bond. Indeed for the rotations use the integrated
commutator with one site, summable uniformly by the
local generator bounds. Align the input and output
gauges, conjugating the earlier rotations as needed.
For the erasure, on each word with both incident
bonds good, removing a particle at $j$ leaves the
entire failure pattern and all erased endpoints
unchanged. The remaining input has squared norm at
most $2f$. The argument uses the actual state at
each stage. It applies to finite rings, up to the
usual seam convention.

Use the [filled vectors of (SW1)](SWAP.md) for
$V\psi$, with the actual real profile at $c=\cos(2k)$.
That proof is uniform for $c$ near one. Indeed
[the uniform estimates](RESONANT_ANGLE.md#uniform-bounds-at-both-ends)
give (18), the same exponential tails and the same
triple control. By [(30)](ANGULAR_SPIN.md) and
translation covariance, the Hilbert-space vectors
$u_j=Vb_j\psi$ on the interval have a decomposition
$u_j=F_j+E_j$ satisfying
$$
     \sum_{j\in I}\|E_j\|^2\le C J(d+\epsilon^2+f),
     \qquad
     \sum_{j,j+1\in I}\|F_{j+1}-F_j\|^2\le C Jm .
$$
One may use spatial averages for these estimates by
taking the direct sum over translations with square-root
probability weights. Translations act by a common
phase on the annihilators in the moving gauge, so
their Gram matrix on $I$ is unchanged. This also
removes any finite-ring end errors after taking
the bulk limit.

## Entropy estimate

Use the real orthonormal Neumann modes on $J$ sites,
numbered from 0 through $J-1$. For each mode $l$,
the mean occupation $n_l$ is the squared norm of
the corresponding transform of $u$. Indeed bosonic
annihilation out of the zero-one subspace acts
exactly as $b_j$ there, and $V$ is isometric.
Let $p_l,q_l$ be twice the squared norms of the
transforms of $F,E$. Then $n_l\le p_l+q_l$ and
$$
 \sum_{l=1}^{J-1} l^2 p_l \le C J^3m\le C R^3/B,\qquad
 \sum_{l=1}^{J-1} q_l\le C J(d+\epsilon^2+f)\le C R\sqrt\lambda .
$$
The first inequality uses the eigenvalues
$4\sin^2(\pi l/(2J))$. This proves the count bound.

Write $g(x)=(1+x)\log(1+x)-x\log x$ with $g(0)=0$.
The entropy of one mode of mean $x$ is at most
$g(x)$ by comparison to the geometric law. This
function is increasing, concave and subadditive.
Thus the orthogonal entropy is at most
$\sum_{l>0}(g(p_l)+g(q_l))$. The second part is
bounded by $Jg(CR\sqrt\lambda/J)=o(1)$. For any
fixed $a>0$ the first part is at most
$$
          C a R^3/B+\sum_{l\ge1}-\log(1-e^{-a l^2}),
$$
by the scalar geometric comparison. Take the
scaling limit and then $a\to\infty$. This proves
the entropy assertion by subadditivity and the
entropy triangle inequality.

Finally $S(\Gamma_0)\le H(N_0)$, with equality
under number averaging. Since $N_I=N_0+N_\perp$
is a sum of commuting observables, the classical
entropies $H(N_I)$ and $H(N_0)$ differ by at most
$H(N_\perp)\le g(\langle N_\perp\rangle)=o(1)$.
The bound on the physical mean count gives the
last upper estimate by the same geometric comparison.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
