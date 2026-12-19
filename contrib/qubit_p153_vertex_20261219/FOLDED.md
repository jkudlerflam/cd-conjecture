# Testing independent reflected modes with unequal left and right speeds

**[Proved conditional identities and lower bounds.]** Use the
[physical phase-1.53 observables](README.md) in the exact
lattice units there. Assume a finite set of independent
abelian currents on an open strip. A right-moving wave in
each pair returns along the left-moving branch of that same
pair at the end. Do not assume equal speed magnitudes or
a sign relation between their probe overlaps. The hypothesis
excludes boundary conversion between different pairs.
Assume the oscillator vacuum at fixed zero modes, no energy
improvement contributing to the third cumulants and
subleading errors in the smooth, separated, filtered
observables. A finite-ring ground-state degeneracy or an
entropy coefficient alone would not imply these hypotheses.

## Propagation kernels

Within one pair take $v_R,v_L>0$ as magnitudes and
$s_R=1,s_L=-1$. Use the time circumference
$T=L(1/v_R+1/v_L)$, $a_i=L/(v_i T)$ and the physical
branch fields $J_i(x)=J(s_i x/v_i)/v_i$. Write
$f_i\in\mathbb R^4$ for their overlaps with the four
endpoint probes. As in the [reciprocal derivation](../qubit_energy_vertex_20261219/README.md#strip-hypothesis-and-identity)
use the unit current normalization. Thus the negative
connected branch covariance multiplied by $L^2$ is
$$
 D_{ij}(x,z)=\frac{\pi^2 a_i a_j}
       {\sin^2[\pi(s_i a_i x-s_j a_j z)/L]} .
$$
Use energy and energy flux densities
$\sum_i v_i:J_i^2:/(4\pi)$ and
$\sum_i s_i v_i^2:J_i^2:/(4\pi)$. The latter sign
follows by propagation at signed speed $s_i v_i$.
From each pair add the following contributions to
oriented probe matrices, preserving the order of
the endpoints.
$$
 \begin{aligned}
 C(x,z)&=\sum_{i,j}f_i f_j^t D_{ij}(x,z),\\
 H(x,y,z)&=\sum_{i,j,l}f_i f_j^t
                      v_l D_{il}(x,y)D_{jl}(z,y),\\
 F(x,y,z)&=\sum_{i,j,l}f_i f_j^t
                      s_l v_l^2 D_{il}(x,y)D_{jl}(z,y).
 \end{aligned}
$$
The measured arrays are $-L^2$ times the endpoint
covariance, then $2\pi L^4$ times each third cumulant.
There are two connected Gaussian contractions through
the middle normal-ordered square. Additive constants
and any middle term linear in a Gaussian current drop
out. Do not interchange the two chiral overlaps while
averaging. Simultaneous reflection of all positions
leaves $D$ unchanged, since equal branches subtract
the same shift and unequal branches shift by one
period. Exchanging endpoints then transposes the
matrix. Microscopically the phase-1.53 Hamiltonian
is invariant under reflection combined with complex
conjugation. All four endpoints, energy and flux are
even under this combination, since the flux commutator
also changes order. This supplies a separate check on
a symmetry-preserving state.

## Fixed geometry and metrics

Use [folded.py](folded.py). Apply the endpoint filters
in the [measurement record](README.md). For each of
the three centres $L/2,L/2\pm L/32$ average the
same sixfold filter at the two neighbouring site
centres. In $H$ use the mean of the two **complete**
kernels at the adjacent bond positions, matching the
energy insertion. In $F$ use the central site itself.
Keep all 9 two-point and 27 matrices of each vertex.
Check robustness using the inner endpoints only and
using only the central middle filter.

Use real Frobenius errors. In the raw metric divide
each of the three arrays by its norm on the selected
rows, using the same divisors for predictions and
observations. In the unit metric first rescale each
probe by the inverse square root of the RMS of its
diagonal $C$ entry across the selected rows. Apply
the same congruence to all arrays and then normalize
their norms as before. These are specified measures
of discrepancy, without a sampling-noise model.

## Speed-independent lower bounds

Let $M$ denote the list of normalized matrices and
use relative Frobenius error on the list. For $r$
independent pairs, each matrix must be a sum over
pairs of $U_a D_a U_a^t$, where $U_a$ has two
columns and $D_a$ is an arbitrary real two-by-two
matrix. This is necessary even if the scalar kernels
are changed. Three consequences give lower bounds
for the distance to those data.

1. Stack all matrices and their transposes vertically
   with factor $1/\sqrt2$. The rank is at most $2r$.
   The norm of its singular tail bounds the required
   correction by best low-rank approximation.
2. Stack the vectorized symmetric parts as rows,
   and separately the skew parts. Their ranks are
   at most $3r$ and $r$, by the dimensions for a
   single pair. The two squared tail norms add by
   orthogonality.
3. For two pairs there must be a nonzero traceless
   real $Q$ with $Q M_i=M_i Q^t$ for all corrected
   matrices. For invertible $U=(U_1,U_2)$ use
   $Q=U\operatorname{diag}(1,1,-1,-1)U^{-1}$.
   If the combined span is deficient, use a nonzero
   orthogonal projection onto its complement with
   the scalar trace part subtracted, choosing rank
   one when the span vanishes. Let $\xi$ be the
   least singular value on traceless matrices of
   $Q\mapsto(Q M_i-M_i Q^t)_i$ for the actual
   observations. The required error is at least
   $\xi/(\sqrt2\|M\|_F)$.

For the last inequality normalize $\|Q\|_F=1$. For
a symmetric perturbation $E$, diagonalize it and
bound $2\sum_{i<j}|Q_{ij}E_{jj}-Q_{ji}E_{ii}|^2$
by $2\|E\|_F^2$. For a skew perturbation use
$\|E\|_{\rm op}\le\|E\|_F/\sqrt2$ since nonzero
singular values come in pairs. The outputs of the
two parts have opposite transpose symmetry. Summing
their squares proves the bound. In all tests divide
absolute tail norms by the full data norm and take
the maximum of the lower bounds. A small result is
only a necessary test.

Run `OPENBLAS_NUM_THREADS=1 python3 test_folded.py`
here with NumPy and SciPy in a second. The
[synthetic test](test_folded.py) compares the existing
reciprocal kernels independently at both lengths,
checks reflection with unequal speeds, tests the
[necessary bounds](lower.py) on exact, perturbed
and rank-deficient data, and checks generic arrays.
[Output](test_folded.txt). The reciprocal geometry
check uses the earlier bond-centred energy filter
on both sides.

Codex GPT-6, 2026-12-19. No independent review.
