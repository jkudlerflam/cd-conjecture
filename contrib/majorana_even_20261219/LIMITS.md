# Thermal, spectral and interval limits for even perturbations

**[Proved.]** Keep the [hypotheses and symbols of (1)](README.md).
All estimates below hold for sufficiently small $|t|$ and
large $J$. Use per-cell free energies
$f_K(T)=-T J^{-1}\log\operatorname{Tr} e^{-K/T}$, with
the analogous notation for a thermodynamic limit when it
exists. At $T=0$ take ground energies. Let $e_X,e_Y$ be
the two infinite-volume free ground densities. The
unperturbed slopes are $v_j$ with multiplicity.

## Uniform control of the two sea energies

The unrestricted sea of $Y$ in either mesh has energy
$J e_Y+O(1/J)$. Its parity can be adjusted at cost
$O(|t|+1/J)$ by a mode near an original zero.
In the first estimate the mesh-dependent term is the sum
of $\tfrac12\operatorname{tr}\min(h+tm,0)$ over the
momenta, with scalar offsets common to both meshes. To
see uniform quadrature, this function is the minimum
over fixed matrices $0\le D\le I$ of
$\tfrac12\operatorname{tr}(D(h+tm))$. Their second
derivatives are bounded above uniformly. Subtracting
a fixed positive quadratic gives a concave function
on any bounded lift of the circle. Thus the original
periodic first derivative has bounded variation uniformly
in $t$, and the Fourier coefficients are $O(j^{-2})$.

For comparing **centred** levels when $J|t|\to0$ we
use the stronger assertion that the difference of
the two quadrature errors for $Y$ and $X$ on a given
mesh is $O(|t|)$. It suffices that the difference of
the two trace functions has total variation $O(|t|)$.
Within distance $C|t|$ of an original zero this follows
from the uniform Lipschitz bound. Outside those arcs
differentiate the two traces. The term containing
$t m'$ is $O(|t|)$. For
$\operatorname{tr}((P_t-P)h')$ use the eigenbasis of
$h$. Rows associated to an eigenvalue bounded away
from zero are $O(|t|)$ in $P_t-P$, by opposite-sign
separation. Among the crossing branches, at distance
$\rho>C|t|$, the diagonal entries are
$O(t^2/\rho^2)$ since they are squared leakage norms.
The off-diagonal entries are $O(|t|/\rho)$ while
the off-diagonal entries of $h'$ in the smooth
crossing frame are $O(\rho)$ by differentiating
the eigenvector equations. Integration gives the
required variation, including coincident crossings.

## Comparing energies

For any $0<\theta\le1/2$, [estimate (2)](README.md)
and $ab\le\theta a^2+C b^2/\theta$ give the form bounds
$$
 (1-\theta)(Y-J e_Y)-B_\theta
       \ \le K-J e_Y\le\
 (1+\theta)(Y-J e_Y)+B_\theta,\qquad
 B_\theta=C(Jt^2/\theta+|t|+\theta/J).
                                                               \tag{3}
$$
In fact $J\mathcal E$ differs from
$\langle Y\rangle-J e_Y$ by $O(1/J)$. The possible
parity-changing part of the remainder is bounded by
its full norm. Choosing $\theta=1/2$ gives
$$
        |f_K(0)-e_Y|\le C(t^2+J^{-2}).
$$
Any state within $J\varepsilon$ of the minimum therefore
satisfies
$$
     \mathcal E\le C(\varepsilon+t^2+J^{-2}),\qquad
     J^{-1}\langle N_X\rangle\le C(\sqrt\varepsilon+|t|+J^{-1}).
                                                               \tag{4}
$$

## Thermal limit

For thermodynamic free energies take $T\to0$ with $|t|/T\to0$.
Then
$$
 f_K(0)-f_K(T)=
     \left(\frac\pi{24}\sum_j |v_j|^{-1}+o(1)\right)T^2 .
                                                               \tag{5}
$$
Use thermodynamic limits at each fixed $t,T$, or the
corresponding upper and lower limits. For $Y$ the parity
constraint costs zero density by toggling one mode.
The free drop is the integral in $dk/(2\pi)$ of
$$
      \frac T2\sum_a\log(1+e^{-|\lambda_a(h+tm)|/T}).
$$
Eigenvalue displacements are $O(|t|)$ by ordered
comparison, giving the free answer of $X$ to
$o(T^2)$ by rescaling near each transverse crossing
and bounding the tails exponentially. This proves
(5) for $Y$. Apply (3) by eigenvalue comparison at
temperatures $T/(1\pm\theta)$ with fixed $\theta$,
then let $\theta\to0$. The entropy density, including
either one-sided derivative when the limiting free
energy exists, is twice the coefficient in (5)
times $T+o(T)$ by bounding it with secants at
$(1\pm s)T$ and then letting $s\to0$.

For finite rings an unrestricted Gibbs state satisfies
(4) with $\sqrt\varepsilon$ replaced by $T$ on the
right of the second bound. Indeed at temperature $2T$
the logarithm of the free partition function centred at
its unrestricted mesh sea is bounded by
$C(1+J(|t|+T))$, by the mode count in (2)'s proof.
By (3) at fixed $\theta$ this bounds the interacting
free drop at $2T$ by $C(t^2+T^2+J^{-2})$ in density.
The energy excess at $T$ is at most twice this drop by
the Gibbs variational principle. This argument includes
temperatures smaller than the lowest nonzero free level.

## Finite-size spectra

Let $J\to\infty$, $J|t|\to0$. Compare
$$
                 J(K-J e_Y),\qquad J(X-J e_X).                 \tag{6}
$$
Their ordered eigenvalues differ by $o(1)$ at every
index where either list is below a fixed upper bound,
uniformly over those indices. Their exponential traces
with any fixed negative exponent differ by $o(1)$.

First compare $Y$ and $X$ at their respective bulk
centre. Within a mesh one can track quasiparticles
of the same signed energy along the straight
interpolation until they reach zero. More explicitly,
outside the momenta within $C/J$ of an original zero,
no sign can change. Positive excitation energies there
are matched within $O(|t|)$ by ordering. Only a bounded
number of modes can lie in the remaining windows and
be within $C'/J$ of zero. High modes at these momenta
are matched in the same way. At a sign change the
occupation labels may be complemented. In detail,
isolate the finite cluster of positive and negative
one-particle levels within an order-$1/J$ cutoff chosen
with gap at least $c/J$ on each side, possible in
$[1/J,2/J]$ by the mode count. The cluster and its
complement transport continuously in real Majorana
coordinates. In the complement the vacuum parity cannot
change during this transport, since its symbol stays
invertible there. On the cluster the unrestricted
finite Fock Hamiltonian changes in norm by $O(|t|)$
in transported coordinates. Indeed projection rotation
is $O(J|t|)$ by separation and the old restricted norm
is $O(1/J)$, or transport along the interpolation with
generator off-diagonal between the cluster and its
complement, so the compressed derivative is only the
compression of the symbol derivative. The latter choice
follows by integrating the commutator of the projection
derivative with the projection. The orthogonal transport
starts at identity and preserves total parity. This
compares both parity restrictions even at exact grid
zeros, with the cluster vacuum shift also $O(|t|)$.

A bounded rescaled excitation energy uses only boundedly
many modes. The two bulk-centred sea energies differ
by $O(|t|)$ on each mesh by the variation estimate.
This proves the spectral comparison with $Y$. Use
(3) with $\theta\to0$, $(Jt)^2/\theta\to0$ to transfer
it to $K$. Any bounded number of small $J$ is irrelevant.
For every fixed $z>0$ the centred free traces with
exponent $-z/2$ are bounded by the same excitation count
and the uniform sea error. The interacting traces with
this exponent are bounded by (3). This gives a uniform
exponential tail for the traces at $-z$, proving the claim.
The thermodynamic ground density of $K$, when defined,
may replace $e_Y$ since $J^2t^2\to0$.

## Spin entropy

Take a cell-translation-invariant state with the excess
in (4). Then on $\ell$ whole cells, in natural units,
$$
 S(\ell)=(d_*/12+o(1))\log\ell,\qquad
    1\ll\ell,\qquad \ell(\sqrt\varepsilon+|t|+J^{-1})\to0 .
                                                               \tag{7}
$$
Use $T$ in place of $\sqrt\varepsilon$ for invariant Gibbs
states. First dephase parity at cost at most $\log 2$
in interval entropy, then split into twists, with mixing
cost at most another $\log 2$. The state in each sector
is translation invariant with the corresponding fermion
twist. A bounded number of grid zero modes can use
translation-adapted polarizations except when real
unpaired modes require pairing across momenta. In that
case their **local** weights on $\ell$ cells are still
$O(\ell/J)$, and their total occupation at most a constant.

Apply the [restricted covariance and excitation
argument](../d8_scaling_20261218/ENTROPY.md#step-2-the-restricted-free-covariance)
to the original sea using (4), as in the [Majorana
application](../d4_crossings_20261219/ENTROPY.md#the-reference-entropy).
Its averaged occupation requirement is exactly
$\ell\langle N_X\rangle/J=o(1)$. For clarity about
multiple zeros, the left and right limiting negative
projectors commute. On the crossing subspace their
ranges are complementary in the derivative eigenbasis.
Thus the [block determinant argument](../d8_microscopic_matching_20261207/FREE_ENTROPY.md#the-determinant-at-a-fixed-counting-angle)
counts one jump eigenvalue $e^{\pm i\theta}$ per branch
even when the signs differ at one momentum. The finite
number of derivative jumps and smooth pieces give the
same cross-boundary trace norm estimate. Doubling the
Majorana covariance gives coefficient $d_*/6$ for the
complex sea and halving yields (7).

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
