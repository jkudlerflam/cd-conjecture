# A physical gap bound and two bond spectra

**[Proved.]** In the [slow dynamics theorem](SLOW.md)
let $\Delta_{\rm spin}$ be the infimum of the **positive**
energy spectrum of the physical infinite chain in the
ground-state representation. In particular zero-energy
degeneracies are discarded. Then
$$
     \limsup\frac{\Delta_{\rm spin}}{g^2\log(1/|g|)}
                                      \le 8\min(|t|,z_*(t)).     \tag{66}
$$
In fact the upper bound holds using even local spin
excitations alone. On the exact cancellation line or
for $h=o(g^2\log(1/|g|))$ this gives
$\Delta_{\rm spin}=o(g^2\log(1/|g|))$.
It allows a smaller nonzero gap at each fixed coupling.

## Positive spectral weight

Write $\gamma=g^2\log(1/|g|)$. For a fixed even
local slow operator $O$, (60) gives the characteristic
function of the physical spectral measure on
$O\Omega$ with energies divided by $\gamma$, using
$\langle\tau_{a/\gamma}(O^\dagger)O\rangle$.
Therefore every smooth compactly supported energy
test converges to its average under the two free
measures. This follows by Fourier inversion and
dominated convergence since the Fourier transform
of the test is integrable. The test can be supported
strictly above zero.

For (61) the one-particle excitation energies are
$$
                     E(k)=4\sqrt{t^2\sin^2 k+z_*^2\cos^2 k}.
$$
Indeed the Hermitian hopping in the $k,k+\pi$
coordinates is a sum of anticommuting Pauli matrices
with coefficients of magnitudes $2|t\sin k|$ and
$2z_*|\cos k|$ as in (53). The commutator doubles
these eigenvalue magnitudes. The positive band
gives the annihilation subspace and its conjugate
the creation subspace, from the Fourier vacuum.
Their isolated zeros at $t=0$ do not affect packets.

For any $\eta>0$ choose two orthonormal creation
packets for one sign with one-particle energies
strictly positive and below $4\min(|t|,z_*)+\eta$.
They can be taken supported on two small disjoint
compact intervals of momenta, avoiding any zero.
This works also for the constant dispersion.
Their product on the vacuum has unit norm with
the usual normalized CAR, and its energy lies in
the pair sum of these compact supports. Indeed
its autocorrelation is the determinant of the
two one-particle correlations by Wick's rule,
with zero cross terms by disjoint momentum
supports. A nonnegative smooth test in
$(0,8\min(|t|,z_*)+2\eta)$ can cover this sum.
Approximate both packets by finite spatial
truncations in $\ell^2$. The CAR norm bound shows
the product still has positive test weight for
a fixed sufficiently long truncation. It is now
an even **local spin** operator by cancellation
of the Jordan–Wigner prefixes. The other sign
contributes nonnegatively. Convergence of the
test yields (66) as $\eta\downarrow0$, without
using any continuity of the spectral edge.

## A single physical bond

At $t=0$ put $z=4/\pi^2$ and
$$
 q_l(a)=\frac1\pi\int_0^\pi e^{ikl-4iaz\sin k}\,dk.
$$
For $B_j=Y_j X_{j+1}$ one has
$$
 \lim\langle\tau_{a/\gamma}(B_j)B_j\rangle
                  = (2/\pi)^2+q_0(a)^2-q_1(a)q_{-1}(a).        \tag{67}
$$
Indeed sign changes of the slow Majoranas along
the line remove the alternating signs of the
hopping in each reference. The two factors of
the transformed bond have identical signs.
The uniform free two-point contraction is the
displayed $q_l$ up to reversing $l$, and the
four-field Wick contraction gives (67). In
particular the continuous part is the pushforward
of
$$
              (1-\cos(k-l))\,\frac{dk\,dl}{\pi^2}
 \quad(0<k,l<\pi)
$$
by $4z(\sin k+\sin l)$. It has weight at
arbitrarily small positive energies. Thus this
single bond already witnesses the zero bound
in (66) at cancellation.

At $|t|=1/\pi$, (61) has $z_*=1/\pi$ by the
stationarity equation. Every other hopping vanishes
and the remaining ones have magnitude $2/\pi$.
In the sign where the observed bond is strong
it has a definite ground value, squaring to one.
In the other sign the bond flips the two adjacent
independent dimer energies. Each flip costs $4/\pi$.
Consequently
$$
 \lim\langle\tau_{a/\gamma}(B_j)B_j\rangle
                  =\tfrac12(1+e^{-8ia/\pi}).                     \tag{68}
$$

## Checks

Codex GPT-6, 2026-12-19. No independent review.
Run `python3 spectral.py` with NumPy and SciPy in
a few seconds. The [test](spectral.py) diagonalizes
the slow Clifford models at lengths 4 through 16
in multiples of four, checking the discrete version
of (67) and both signs of the detuning in (68).
It also evaluates the large-imaginary-time
contraction in [the response proof](RESPONSE.md#identifying-the-slow-observable).
[Output](spectral.txt). These finite calculations
check the formulas for the limiting models.
