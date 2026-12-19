# A continuum slow Majorana field on the qubit line

**[Proved, simultaneous limit.]** Use invariant thermodynamic
ground states of
$$
 H=\sum_j[X_jY_{j+1}+((2/\pi)g+h)Y_jX_{j+1}+gZ_jZ_{j+1}],
 \qquad p=|g|\to0,\quad \lambda=\log(1/p),\quad\gamma=p^2\lambda .
$$
Take any $R\to\infty$ with $R=O(\lambda)$ and
$h/\epsilon\to m\in\mathbb R$ where $\epsilon=\gamma/R$.
This includes distances of order $\lambda$, times of
order $1/g^2$ and detuning of order $g^2$.

For $F=(F_0,F_1)$ smooth with compact support on the line,
put
$$
 (I_R F)_j=(-1)^{j(j-1)/2}\sqrt{2/R}\,F_{j\bmod2}(j/R),
 \qquad X_R(F)=x(I_R F).
$$
Use the [even bulk extension](RESPONSE.md#positivity-on-the-full-majorana-algebra)
for odd fields. Even packet products at a given time
come from physical finite spin intervals. Write
$X,Z$ for the two Pauli matrices acting on the parity
components, $z_0=4/\pi^2$, and
$$
 H_\sigma=4i(m Z X-\sigma z_0 X\partial_x),\qquad
 \Pi_\sigma={\bf1}_{(0,\infty)}(H_\sigma).
$$
The evolution $\tau$ is the actual infinite-chain
Heisenberg evolution. Uniformly on compact time sets,
$$
 \left\langle\prod_j\tau_{a_j/\epsilon}(X_R(F_j))\right\rangle
 \longrightarrow
 \frac12\sum_{\sigma=\pm1}
 \omega_\sigma\left(\prod_j\chi(e^{ia_jH_\sigma}F_j)\right).      \tag{101}
$$
Here $\chi$ is complex linear, $\chi(F)^*=\chi(\bar F)$,
$\{\chi(F)^*,\chi(B)\}=2(F,B)$ with the usual
$L^2(\mathbb R,\mathbb C^2)$ inner product linear
in $B$. Each $\omega_\sigma$ is the Wick state with
$$
     \omega_\sigma(\chi(F)^*\chi(B))=2(F,\Pi_\sigma B).
$$
In particular the positive one-particle dispersion
is $4\sqrt{m^2+z_0^2 k^2}$ in units of $\epsilon$.
The massless field at $m=0$ concerns this scaling
limit. It does not identify a microscopic Virasoro
charge at fixed couplings.

## Propagation of words

In the gauge $\rho_j=(-1)^{j(j-1)/2}$ one has
$$
 (\rho D\rho b)_j=2(b_{j+1}-b_{j-1}),\qquad
 (\rho D_a\rho b)_j=2(-1)^j(b_{j+1}+b_{j-1}).
$$
Thus Riemann sums preserve inner products in the limit,
$\|DI_R F\|_2=O(1/R)$, and Taylor expansion gives
$$
 \|i((h/\epsilon)D_a-\sigma z_0 R D)I_R F
                                      -I_R H_\sigma F\|_2\to0.
$$
The Fourier symbol of $H_\sigma$ is Hermitian and
squares to $16(m^2+z_0^2 k^2)I$. Its unitary group
preserves smooth compactly supported functions on
bounded time sets with uniform support and derivative
bounds. Indeed the transport part of $iH_\sigma$ is
two translations at speeds $\pm4z_0$ in the $X$ basis.
Iterate Duhamel's formula for the constant matrix
$-4mZX$. Every term stays within the same speed cone,
and its derivative of each fixed order is bounded by
the initial derivative norm times
$(4|m a|)^n/n!$ in the component supremum norm in that basis.

Fix a sign and a packet word $W_R(a)$ evolved by
$F\mapsto e^{iaH_\sigma}F$ on every factor. With
$P_b,\psi_\sigma$ from [(98)](GENERATOR.md),
$$
 \left\|\frac d{da}
       \left(e^{-iaG/\epsilon}P_b W_R(a)\psi_\sigma\right)
                                               \right\|\to0 .
$$
Indeed the preceding Taylor estimate gives the required
cancellation with the generator in (98), using
$\|x(f)\|\le\sqrt2\|f\|_2$. All estimates are uniform
on compact sets by applying (98) along arbitrary
sequences of times there. Integrate, then discard
$P_b$ at both endpoints by the first line of (98).
It follows that
$$
       e^{iaG/\epsilon} W_R(0)\psi_\sigma
                         =W_R(a)\psi_\sigma+o(1)                \tag{102}
$$
in norm. This includes the empty word. In an ordered
multitime product, start with the rightmost unitary
acting on $\psi_\sigma$, use (102), multiply by
the next packet and repeat. The accumulated errors
still vanish by boundedness. This evolves every argument
by its own time with a common sign.

## Determining the state from positivity

Take any subsequential limit of equal-time moments on
$\psi_\sigma/\|\psi_\sigma\|$. Such limits exist on a
countable dense set by diagonal extraction and extend by
the CAR norm bound and Riemann sums. Positivity and the
CAR pass to the limit, defining a state $\omega$.
Equation (102) gives
$$
 \omega(\chi(F)^*\chi(e^{iaH_\sigma}F))
 =\lim\| \psi_\sigma\|^{-2}
 \langle X_R(F)\psi_\sigma,e^{iaG/\epsilon}X_R(F)\psi_\sigma\rangle .
$$
Hence the left side has spectral measure supported on
nonnegative energies. Test against smooth functions
supported on negative energies and use Fourier inversion
and bounded convergence on the right. This holds for
all $L^2$ arguments by density.

In detail, the bounded positive form
$\omega(\chi(F)^*\chi(B))=(F,C B)$ gives measure
$(F,C\,dE_{H_\sigma} F)$ on the left. For $F$ in
the negative spectral space it is supported on
negative energies, so it vanishes. Thus $\chi(F)$
kills the cyclic vector on that space. Complex
conjugation interchanges the positive and negative
spaces, and there is no $L^2$ kernel even at $m=0$.
Moving annihilators to the right by the CAR now gives
the stated covariance and Wick recursion. This
determines every subsequence. The compact families
of evolved test functions have uniform convergence
of moments by the same bounds, or by extracting
convergent time subsequences.

Finally $\Omega=\psi_++\psi_-$. Cross terms of the
resulting equal-time words vanish since we can replace
$\psi_\sigma$ by $Q_\sigma\Omega$ at vanishing cost.
Both $Q$ commute with every sampled packet by disjoint
support and $\|Q_+Q_-\Omega\|\to0$ by (77).
The two squared norms tend to $1/2$. This proves (101).

## Positive spin spectrum

Every open subinterval of $(8|m|,\infty)$ contains
positive spectrum of $G/\epsilon$ in the even spin
subspace for all sufficiently small $p$. In particular
$$
 \limsup\frac{\Delta_{\rm spin}}{\epsilon}\le8|m| .              \tag{103}
$$
To see this choose two smooth normalized creation
packets in the positive space for one sign, with
disjoint compact Fourier supports such that their
pair sums of energies lie in the interval. One can
take small supports about opposite nonzero momenta.
In that vacuum the product applied to the vacuum
has squared norm four and spectral support inside
the interval, by the two-by-two Wick determinant.
Choose a nonnegative smooth energy test supported
in the interval equal to one on those sums. By the
CAR norm bound it still sees positive weight after
approximating both arguments in $L^2$ by smooth
functions of compact **spatial** support. The other
sign gives nonnegative weight. Transfer the test
by (101) and Fourier inversion as in [(66)](SPECTRUM.md).
The lattice products are even, so their spectral
weights occur in the physical spin representation.
This proof makes no lower bound assertion on the gap.

For $g^2=O(|h|)$ and $|h|=o(\gamma)$ choose
$R=\gamma/|h|$ and pass to fixed signs. This gives
$\limsup\Delta_{\rm spin}/|h|\le8$. Together with
(97) and (66), a subsequence argument gives throughout
$|h|=O(\gamma)$
$$
                \Delta_{\rm spin}\le 8|h|+o(g^2+|h|).
$$

Codex GPT-6, 2026-12-19. Analytic proof.
No independent review.
Run `python3 continuum.py` with NumPy in under a
second. The [test](continuum.py) checks the continuum
square and convergence of the folded lattice
generator and propagator in both signs.
[Output](continuum.txt).
