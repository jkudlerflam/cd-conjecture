# A qubit obstruction even after optimizing the bond

**[Proved counterexample to a uniform finite-ring
bound.]** Fix $L\ge4$ and $1\le N<L/2$.
At $q=2\pi N/L$ both of the following are
unbounded over translation-invariant nearest-neighbour
qubit chains with unique ground states and bounded
couplings.

1. The [bond-independent site response](README.md#exact-microscopic-definition).
2. The infimum of the **raw** bond inverse moment
   over every Hermitian one-site telescoping change.

The second conclusion allows arbitrary, even unbounded,
choices of the gradient coefficient separately for
each Hamiltonian. There is also a sequence with
$L\to\infty$, $q\to0$ and $Lq\to\infty$ for which
both quantities diverge. The Hamiltonian varies in
that sequence. This refutes a uniform-in-couplings
finite-size route to [open problem 2](../../README.md#open-problems).
It does not refute a thermodynamic bound obtained
by fixing the Hamiltonian first.

## Bond and unrestricted ground

Use $n=(I-Z)/2$, $\sigma^\pm=(X\pm iY)/2$, and
$$
 h=-e^{i\phi}\sigma^+\otimes\sigma^-
   -e^{-i\phi}\sigma^-\otimes\sigma^+
   +\frac{\mu}{2}(n\otimes I+I\otimes n).
$$
In hopping units let
$$
 \theta=\pi/L,\quad x=N\theta,\quad
 \mu=2\cos\theta\cos x,\qquad
 \phi=\theta-\delta,\quad 0<\delta\ll1 .
$$
There are two real controls before specifying this
family. In the site basis the Hamiltonian uses one
reversible hopping pair and one on-site projector
per site. Its coefficients remain bounded as the
phase approaches the crossing.

The Jordan–Wigner fermion momenta are antiperiodic
for even particle number and periodic for odd,
with energies $\mu-2\cos(k-\phi)$. For **each**
particle number $a=1,\ldots,L$ the $a$ best momenta
are the consecutive set
$-(a-1)\theta,-(a-3)\theta,\ldots,(a-1)\theta$
taken modulo $2\pi$. Indeed $0<\phi<\theta$ and
on the required grid this is the set of $a$
closest points on the circle to $\phi$. There is
no tie for the last one. Summing gives
$$
              E_a=\mu a-2\cos\phi\,\frac{\sin(a\theta)}{\sin\theta},
$$
also valid at $a=0$. These energies are strictly
convex in the integer index. The unique minimum
is $N$ provided
$$
 2\cos\phi\,(\cos x-\tan(\theta/2)\sin x)
   <\mu<
 2\cos\phi\,(\cos x+\tan(\theta/2)\sin x).
$$
Both inequalities are strict at $\delta=0$ and
persist for all sufficiently small positive $\delta$.
This proves ground selection over all spin sectors.

## One transition suffices

Transfer the particle at $k=-(N-1)\theta$ to
$k+q=(N+1)\theta$. This is an allowed excitation
within the spin sector and costs
$$
                       \omega=4\sin x\sin\delta.
$$
The site response has the one-particle vertex
$(e(k)+e(k+q))/2$ by sharing the hopping between its
endpoints. Thus this transition alone gives
$$
     \mathcal F_L(q)\ \ge\
         \frac{(\mu-2\cos x\cos\delta)^2}{L\omega^2}.
$$
The numerator has nonzero limit for $N<L/2$.
In particular both single-particle energies are
negative for sufficiently small $\delta$. Occupying
the extra negative level on this grid would change
the particle parity. This is why the [filled-sea
bound](BOUND.md) does not apply.

In the raw bond convention use phase $e^{iq(j+1/2)}$,
which has the same absolute response as $e^{iqj}$.
The two hopping terms give $-2\cos\delta$ and the
field gives $\mu\cos x$ for the same transition
up to the common phase of the Slater determinants.
Write the one-site gradient operator as
$A=a I+b n+c X+d Y$ with real coefficients.
The last two terms change particle number, the
identity cancels, and the remaining contribution
is $2i b\sin x$ up to sign in the same convention.
It cannot reduce the real matrix element. Hence
$$
   \inf_A F_{h+\nabla A,L}(q)\ \ge\
                  \frac{(\mu\cos x-2\cos\delta)^2}{L\omega^2}.
$$
This also diverges.

Finally take $L=k^2$, $N=k$, $\delta=L^{-4}$ at
large positive integers $k$. The change in $\cos\phi$
from $\cos\theta$ is at most $\delta$, smaller than
the spacing margin of order $L^{-3/2}$ in the
two density inequalities. Then $\omega=O(L^{-9/2})$
and the absolute site and raw amplitudes are of
orders $L^{-2}$ and $L^{-1}$ respectively. The
lower bounds grow at least as $L^4$ and $L^6$.

## Direct check

Run `python3 twist.py` with NumPy in about one
second. The [spin matrices](twist.py) check the
ground energy, excitation gap, two matrix elements,
a gradient with three Pauli components and the
site lower bound at $(L,N)=(4,1),(6,2),(8,3)$
with $\delta=10^{-3},10^{-5}$.
[Output](twist.txt). Codex GPT-6, 2026-12-19.
No independent review.
