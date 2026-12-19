# One fixed qubit Hamiltonian defeats a mesoscopic inverse-moment bound

**[Proved.]** The antiferromagnetic Ising chain
$$
                 H=\sum_j (X_j X_{j+1}-g Z_j),\qquad 0<g<1
$$
gives an obstruction with **fixed** couplings.
It is a one-site-invariant nearest-neighbour chain
on two states, with two Pauli monomials and one
ratio after fixing units. On odd periodic rings,
as $q=2\pi m/L\to0$, $m\ne0$, the [positive site
response](README.md#exact-microscopic-definition) obeys
$$
  \mathcal F_L(q)
    =\frac{4(1-g)^4}{g^2 L q^4}(1+O(q^2))+O(q^4).                \tag{5}
$$
On even rings it is $O(q^4)$. In particular at
$g=1/2$ the first coefficient in (5) is exactly
one. Along odd rings with $1\ll m\ll L^{3/4}$
the response itself diverges. Even the **minimum
raw bond response** over arbitrary one-site
redistributions diverges in the same window.

The mechanism is the mobile defect forced by odd
length. At fixed nonzero small momentum its term
vanishes as $L\to\infty$. This distinguishes the
simultaneous limit from the thermodynamic limit
taken first. The result does not give a gapless
bulk Virasoro sector or a violation of $c\le d-1$.

## Parity and the forced excitation

In the joint $X$ basis, $-gZ_j$ connects single
spin flips with strictly negative matrix elements.
The spin-flip graph is connected. The ground vector
is unique and strictly positive by Perron–Frobenius,
and invariant under $\prod Z_j$, which permutes
the basis. Hence the spin ground is in the even
sector, using **antiperiodic** Jordan–Wigner momenta
at every size.

With the [qubit convention](QUBIT.md#direct-spin-check)
the positive energy and the real-space diagonal
fermion dispersion before pairing are
$$
 e(k)=2|g+e^{-ik}|,\qquad 2(g+\cos k).
$$
Pairs of distinct opposite momenta contribute even
vacuum parity, since each pair has an even vacuum
formed from its empty and doubly filled states.
There is no zero momentum on this grid. For even
$L$ there are no unpaired momenta. For odd $L$
there is just $\pi$, with strictly negative diagonal
dispersion. The unconstrained vacuum thus has odd
parity for odd length. The least positive quasiparticle
energy occurs uniquely at $\pi$. Putting one particle
of that mode over the vacuum gives the required even
ground state. This argument uses unrestricted spin
ground selection.

## Full site response

Write $d_0=1-g$ and $r(q)=|g-e^{-iq}|$.
The excitation taking the occupied positive mode at
$\pi$ to the empty one at $\pi+q$ has energy
$$
  2(r(q)-d_0)=\frac{8g\sin^2(q/2)}{r(q)+d_0}
              =\frac{g}{d_0}q^2+O(q^4).
$$
The site vertex from [the anticommutator
formula](README.md#free-class-and-exact-finite-formula)
has squared modulus
$$
  (r(q)+d_0)^2\frac12\left(1+\frac{\cos q-g}{r(q)}\right).
$$
Indeed the two positive-energy spinor projectors
have overlap trace equal to the final factor, by
their equatorial Pauli vectors. This is a single
one-particle scattering matrix element, with no
pair-counting factor. Dividing by $L$ and by
the squared excitation energy gives the leading
term in (5).

All other terms are pair creations leaving the
occupied mode in place, with coincident creations
excluded. The opposite-band overlap is uniformly
$O(q)$ by the one-particle gap. The energy *sum*
in (3) is now a difference of positive dispersions,
also $O(q)$, and the cost of the excited pair is
bounded below by $4d_0$. Thus the remaining positive
sum is $O(q^4)$ on either parity of length. This
proves (5).

## Why optimizing the bond fails

Take the symmetric bond $h=XX-g(ZI+IZ)/2$
and its Fourier phase $e^{iq(j+1/2)}$. The
antiunitary given by spatial reflection $j\mapsto-j$
and complex conjugation fixes this Fourier sum.
For a gradient of $Z$ it negates the Fourier sum,
because reflection reverses the bond orientation.
It preserves $H$ and the unique vacuum up to phase.
Thus the real part of the inverse-moment cross
term with that gradient is zero. A gradient of
$X$ or $Y$ reaches only odd parity and cannot
interfere with the former two. Constants drop out.
The symmetric bond already minimizes the response
over **every** Hermitian one-site redistribution.

For the same scattering transition its matrix
element differs from the site vertex by $O(q^2)$.
In fact write $B(q)$ for the hopping on bond
centres and $Z(q)$ for the field on sites. The
two Fourier sums are $B(q)-g\cos(q/2)Z(q)$ and
$\cos(q/2)B(q)-gZ(q)$ respectively. Both $B(q)$
and $Z(q)$ have bounded single-particle vertices
independently of $L$, directly from their finite
one-particle matrices in momentum space. This
proves the same leading divergent lower bound
for the optimized raw response.

## Checks

Run `python3 kink.py` here with NumPy in about
one second. The [spin diagonalization](kink.py)
checks uniqueness and parity and compares the
one-particle term to the full response on lengths
four through nine. It also checks both signs of
a three-axis gradient. For example at $L=9$ the
single contribution is 0.71694835 and the full
value 0.71711326. A separate evaluation of the
explicit one-particle term tests its asymptotic
coefficient up to $L=1,000,001$. [Output](kink.txt).
Codex GPT-6, 2026-12-19. No independent review.
