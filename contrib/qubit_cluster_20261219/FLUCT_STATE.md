# The number-averaged qubit state at the fluctuation length

**[Proved.]** Use [the integer count hypotheses](FLUCT_LATTICE.md)
for one interval of fixed scaled length $l>0$, in the symmetric
gas or the physical qubits in the moving gauge. The thermodynamic
limit comes first. The zero-mass edge is excluded. This result
concerns **number-averaged** states, including ground states.
Use $j,x_j,T_j$ and $S_\pm$ of [the Weyl formula](FLUCT_WEYL.md),
and set
$$
    V=S_+(\sqrt p\,1_I),\qquad
       \langle d,f\rangle=S_+(\sqrt p\,1_I,f)
$$
on real mean-zero functions, with polarization on the right.
On an occupied branch $V>0$. Define the centred excitation
state $\sigma$ by
$$
 \operatorname{Tr}\sigma W(f,g)=
 \exp\!\left[-\tfrac12
   \left(S_+(f)-\frac{\langle d,f\rangle^2}{V}+S_-(g)\right)\right].
                                                                    \tag{FQ1}
$$
Let $\sigma_x$ be its coherent displacement by $xd/(2V)$,
multiplying this characteristic function by
$\exp(ix\langle d,f\rangle/V)$. Define $\omega$ on the **full**
interval Fock space, for a massive vacuum branch, by mixing
normalized coherent states over the circular Gaussian amplitude
with covariance $C_l$ of [the thermal process](FLUCT_VAC.md).
At zero temperature $\omega$ is vacuum. Use actual parameters
and omit absent components.

Write $\rho_j$ for the embedded original diagonal count block
including its mass, so $T_j$ is its image under deletion of
the local constant. Use the occupied label $D$ of (FL2),
empty in strict vacuum. Then
$$
 \begin{aligned}
 \sup_{j\ge0}\left\|\sqrt Z\,1_D(j) T_j
          -a\varphi_V(x_j)\sigma_{x_j}\right\|_1&=o(1),\\
 \sum_{j\ge0}\left\|1_D(j)T_j
          -a Z^{-1/2}\varphi_V(x_j)\sigma_{x_j}\right\|_1&=o(1),\\
 \left\|\sum_{j\notin D}\rho_j-(1-a)\omega\right\|_1&=o(1).
 \end{aligned}                                                     \tag{FQ2}
$$
Use the first two statements when an occupied branch is
available. For reconstruction at each occupied count, project
the approximant to excitation counts $\le j$ and put back
the missing particles in the constant. Projection costs $o(1)$
in the sum by (FQ2) itself. These formulas determine the
whole number-averaged interval state up to $o(1)$ in trace norm.

## Construction and regularity of the Gaussian family

For completeness construct (FQ1) even at parameter values
with vanishing occupied weight. Work in the large Neumann
block reference of [the quadrature calculation](FLUCT_WEYL.md#concentration-for-the-second-quadrature),
at the desired $A,t$ (using the squeezed vacuum at zero).
Place $I$ centrally. The real quadrature of
$P_\perp\sqrt p\,1_I$ commutes with the Weyl operators of
the local mean-zero space. Its variance $V_R$ and covariance
vector $d_R$ with the first quadrature are given by the
cosine versions of $V,d$. For large block size $R$ the
variance stays positive. Measure this quadrature and
displace the local mean-zero modes by $-xd_R/(2V_R)$
at outcome $x$, then average. Equivalently apply this
controlled displacement on the orthogonal mode factors
by the spectral theorem before tracing out the complement.
The joint Weyl formula (FW2), with $u=-\langle d_R,f\rangle/V_R$,
gives the finite-block version of (FQ1).

These states are trace compact with continuous entropy along
the limit. Indeed for any normalized real Haar difference $v$
on a subinterval of size $s\le l$, its mean occupation is
bounded by
$$
 \tfrac14\sum_{j\ge1} (s_+(q_j)+s_-(q_j)-2)
                     |\langle e_j,v\rangle|^2\le C_l s^3.
$$
The first inequality follows by adding the two quadrature
variances, since conditioning subtracts a nonnegative
term and the vacuum variances sum to two. For the second,
the multiplier sum minus two is nonnegative, bounded by
$C/q^2$ at small $q$ and $C/q^4$ at large $q$ by expansion
of the reciprocal squeeze factors and the exponentially
decreasing thermal correction. Also
$|\langle e_j,v\rangle|\le C s^{3/2}q_j/\sqrt R$
by cancellation. Thus the geometric entropy bounds and
tail occupations are summable over dyadic levels uniformly.
Projection to finitely many modes and then bounded count,
as in [(FM3)](FLUCT_MODES.md#compactness-and-entropy),
gives compactness and entropy convergence.

The limiting Weyl formula is (FQ1) by the line limit in
(FW2). It determines each state uniquely. Indeed on finitely
many modes the Gaussian integral of the displacement
operators with weight $\exp(-\|z\|^2/2)$ and measure
$\prod d^2z_i/\pi$ is the vacuum projector, as follows
by taking coherent matrix elements and completing squares.
Conjugating by displacements gives every coherent diagonal
element, which determines all number matrix entries by
the power series after removing the Gaussian factor.
Finite-mode marginals determine a Fock state by increasing
the mode span and approximating finite-particle vectors,
with the omitted modes tending in probability to vacuum.
This proves existence, trace continuity and entropy
continuity of $\sigma$ for converging parameters. The
vectors $d$ vary continuously in norm by boundedness
and dominated convergence of the first multiplier on
the fixed test $\sqrt p\,1_I$. Displacements act strongly
continuously, so $\sigma_x$ is trace continuous jointly
in parameters and bounded $x$ and has entropy
$\mathcal S(\sigma)$.

## A vector estimate before taking norms

Work in the gas with the parent occupied event $D'$ from
[(FL3)](FLUCT_LATTICE.md#a-parent-containing-the-sample).
Let $T'_j$ be the substate at local count $j$ including
this parent selection. Number average the parent first.
Then
$$
 \sum_j\|T'_j-1_D(j)T_j\|_1\le C/Z
$$
by the classifier error, since within each $j$ the difference
up to sign is positive. We claim that $T'_j$ have subnormalized
purifications $\psi_j$ on common factors such that
$$
 \sum_{j\in\mathbb Z}\|\psi_{j+1}-\psi_j\|^2\le C/Z .           \tag{FQ3}
$$
Use zero vectors off the possible counts.

Indeed purify the parent, retaining count $n$ as a separate
ancilla label. At total local count $j$, delete the constant
occupations of **both** the interval and complement in
the parent. Keep both excitation spaces and the ancilla.
Given $n,j$ the complementary count is fixed, so tracing
the complement and ancilla gives $T'_j$. The deletion
keeps all coherences between different local excitation
numbers. For computing the vector difference resolve its
squared norm into sectors of fixed excitation numbers
$k_i,k_u$ of the two parts and fixed $n$. On each sector
the two compared vectors have local constant occupations
$j+1-k_i,j-k_i$ and complementary occupations summing
with these to $m=n-k_i-k_u$. Hence their difference is
precisely the vector difference controlled in
[the proof of (FL4)](FLUCT_LATTICE.md#one-step-regularity-in-every-direction),
before any scalar norms are taken. This proves (FQ3).

Interpolate $Z^{1/4}\psi_j$ linearly between $x_j$.
Their $L^2$ norms and squared derivative integrals are
bounded, the latter by $Z$ times (FQ3). This gives uniform
bounds and a common $1/2$-Hölder estimate. Thus the same
holds in trace norm for the reduced outer products by
contractivity and the rank-one norm formula. Their traces
are uniformly small outside large compact intervals by
tightness of the scalar second moments in (FL3) and this
modulus of continuity. Also, by local excitation compactness
in [the Weyl proof](FLUCT_WEYL.md#a-single-number-conserving-test-with-two-descriptions),
a finite-rank projection captures arbitrarily high integrated
mass along the limit. The same holds for these interpolants,
by convexity of squared norms on each mesh interval.
The common modulus makes the missed mass uniformly small
pointwise. Projecting a purification now gives uniform
trace approximation. Finite-dimensional compactness and
a diagonal subsequence therefore give a continuous limiting
operator density, with uniform convergence and also $L^1$
convergence by tightness. The step functions taking the
nodal values on the corresponding centred cells have the
same limits.

By (FW1), Fourier uniqueness and the determining Weyl
tests above, this density must be $a\varphi_V(x)\sigma_x$
at the limiting parameters. In fact Gaussian integration
against the displacement phase cancels the subtracted
variance in (FQ1) and produces the cross term in (FW1).
The identification also holds at zero weight. Replacing
the limiting parameters by actual ones costs $o(1)$ by
continuity on compact $x$ and the uniform Gaussian tails.
The parent selection error is still negligible after
multiplication by $\sqrt Z$. This proves the first two
limits of (FQ2).

## The full vacuum component

Repeat [the massive vacuum argument](FLUCT_VAC.md#spatial-tests-in-a-massive-gibbs-state)
with any bounded self-adjoint local observable of norm
at most one commuting with total local count. The measured
outcomes on disjoint translates are still independent
conditional on the reference amplitude because the coherent
state factorizes spatially. The same Lipschitz and bounded
variable estimates apply. At zero temperature use the
vanishing averaged probability of nonvacuum and projection
to the vacuum vector. At fixed block size the branch states
converge on these tests. More explicitly, one may use
matrix units between finite-particle vectors of equal count
in a finite set of local modes, or their real and imaginary
parts. Approximating each localized mode by lattice cell
averages and orthonormalizing gives norm convergence of
the vectors. The extra projection onto vacuum in the
other local modes converges strongly on each fixed particle
sector since the interval multipliers converge strongly.
This justifies the fixed-block passage without operator
norm convergence of a sharp spatial restriction.
Translation invariance and branch agreement then give
the matrix elements of $(1-a)\omega$. The substate traces
converge to the same mass, so positivity and finite-rank
projection give trace convergence. The reference $\omega$
is continuous in trace norm by the Gaussian field
convergence in the vacuum proof.

Finally all parts transfer by the [physical interval
comparison](FLUCT_FIELD.md#transfer-to-physical-counts),
which controls the trace error even after multiplication
by $\sqrt Z$. The number measurements, deletions and
registering of the result are contractions on differences
of states. This proves (FQ2).

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
