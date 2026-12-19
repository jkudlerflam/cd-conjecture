# The physical qubit state and its interval entropy

**[Proved.]** Consider invariant infinite-chain states within
$O(p^2)$ of the thermodynamic ground energy density of
$$
         XY+(s g+\tau\gamma)YX+gZZ,\qquad
 s=2/\pi,\quad p=|g|,\quad \lambda=\log(1/p),\quad
 \gamma=p^2\lambda .
$$
Fix real $\tau$, let $p\to0$ and use $z_*>0$ as determined
in [the detuning formula](DETUNING.md). Define two free
references on the same physical spins by the parity-even
Majorana vacua of
$$
             \sum_j [A_j+(\tau-\sigma z_*(-1)^j)B_j],
                   \qquad \sigma=\pm1 .                         \tag{27}
$$
Take the infinite-volume Fourier vacua, equivalently
the limits with both Majoranas antiperiodic. Then

* Every fixed spin interval converges in trace norm to
  the equal mixture of the two references. This includes
  the parity-odd part even without a parity hypothesis.
* With natural logarithms the actual physical interval
  entropy satisfies
$$
 \frac{S(\ell)}{\log\ell}\ \longrightarrow\
 \begin{cases}
  1/3 & \tau=0,\qquad 1\ll\ell\ll\sqrt\lambda,\\
  1/6 & \tau\ne0,\qquad 1\ll\ell\ll\lambda .
 \end{cases}                                                     \tag{28}
$$

These are simultaneous limits and use no sector selection.
At $\tau=0$ both Majorana chains of (27) are critical.
At fixed nonzero $\tau$ the slow one is gapped. At
$|\tau|=1/\pi$ one alternating slow bond vanishes
exactly in the reference. The entropy coefficients
describe moving windows, with the fixed-Hamiltonian
infrared charge still open.

## Extracting two states

Write $R+1=L\in4\mathbb N$ with $R$ of order $p^{-1/2}$.
Restrict the physical state to these $L$ sites and
average with its conjugate by $\prod_{j=1}^L Z_j$.
This preserves all even expectations and changes
the entropy on any subinterval by at most $\log2$.
As in [the square estimate](SQUARE.md), use the
Jordan–Wigner Majoranas $x,y$ and antiperiodic seams.

Take real smooth functions $f_\pm$ of the open $D_R$
with $\sum f_\sigma^2=1$, $f_+(d)=1$ for $d\ge d_*/2$,
$f_+(d)=0$ for $d\le-d_*/2$ and $f_-(d)=f_+(-d)$,
where $d_*=\pi z_*/2$. One can use sine and cosine of
a smooth transition angle symmetric about $\pi/4$.
Apply these as two measurement operators. The outcome
weights tend to $1/2$ by (13). For a norm-one observable
$O$ on $\ell$ sites,
$$
 \left\|\sum_\sigma f_\sigma O f_\sigma-O\right\|
                      \le C_\tau(\ell+1)/R .                      \tag{29}
$$
Indeed $\|[D_R,O]\|\le 2(\ell+1)/R$. Extend the smooth
functions from $[-1,1]$ to smooth periodic functions
on a longer interval. The absolute Fourier first moment
is finite, so integrating the exponential commutator
proves (29).

For each outcome average its normalized state over
the $L/2$ even translations of the **Majoranas** on the
seamed ring. These automorphisms move $x,y$ together,
putting a minus sign on either as it passes the seam.
They preserve (27), and their full wrap is parity, so
the resulting even states are invariant by two sites.
For an interval starting at site one the mixture of the
two resulting marginals agrees with the original
parity-averaged marginal to $O_\tau((\ell+1)/R)$ in
trace norm. Indeed even spin operators are even
polynomials in the interval Majoranas with no exterior
prefix, so translated samples away from the seam use
(29) and physical translation invariance. At most
$O(\ell)$ samples wrap, and odd expectations vanish.

## Energy in each reference

The active energy per site in the input differs from
$-s$ by $O(p)$ by the interaction norm and (12). Its
average over the outcomes is unchanged on the open sum,
since every $A$ commutes with $D_R$. For the slow part
the two outcome energies in their **own** references
have weighted average per bond
$$
 \begin{aligned}
 \sum_\sigma\langle
   f_\sigma(\tau U_R-\sigma z_* D_R) f_\sigma\rangle
   &=\tau b-z_*\langle|D_R|\rangle
                                 +O_\tau(\lambda^{-1}+R^{-2/3})\\
   &=-F(\tau,z_*)+O_\tau(\lambda^{-1}+R^{-2/3}).
 \end{aligned}                                                   \tag{30}
$$
For the first equality use the commutator estimate
with $U_R$, and (13) to bound the weight of $|D_R|\le
d_*/2$. For the second, the difference from $-F$ in
the main expression equals
$$
  \tau b-\langle D_R^2\rangle/\pi-E(\tau)
                +\langle(|D_R|-d_*)^2\rangle/\pi.
$$
Use (13) and the combination estimate following (18).
Closing the seams and changing normalization costs
$O_\tau(1/R)$ for each species. The corresponding free
minimum densities are $-s+O(1/L)$ and $-F+O_\tau(1/L)$
by (11). Since each excess is nonnegative and both
weights stay bounded below, the active excess in each
state is $O(p+1/R)$ and the slow excess is $O_\tau(1/\lambda)$.
No factorization of the measured state was used.

The active excitation energies are $4|\sin k|$. On
the two-site grid the slow ones are
$4\sqrt{\tau^2\sin^2 k+z_*^2\cos^2 k}$ with cell
momentum $2k$. For each gapless chain at most
$C_\tau(1+L u)$ energies are below $u$. Splitting
above and below the square root of the excess
density, and using the gap for the other case,
bounds the total excitation density in each outcome by
$$
                C_\tau\eta,\qquad
 \eta=\begin{cases}\lambda^{-1/2}&\tau=0,\\
                    \lambda^{-1}&\tau\ne0 .
       \end{cases}                                               \tag{31}
$$
The grid avoids exact zeros since $4$ divides $L$.
The active contribution $O(\sqrt{p+1/R}+1/L)$
is negligible in either regime.

## Local limit, including odd spin operators

For fixed sample size, (31) suffices directly. Write
each Majorana as an excitation annihilator plus its
adjoint relative to the chosen vacuum. The sum of
squared norms of the annihilators on the state vector
(or a purification) over all $2L$ Majoranas is twice
the expected excitation number, by the orthogonal
Majorana change of basis. By two-site invariance,
each individual squared norm is $O_\tau(\eta)$.
In a fixed product move the first annihilator to the
right using the canonical anticommutators and drop
the first creator on the left. Both endpoint errors
are $O_\tau(\sqrt\eta)$ by Cauchy–Schwarz. Recursion
gives the vacuum Wick contractions in the limit.
The contractions converge by Riemann sums. Thus (29)
proves convergence for every even local spin operator.

For an odd Pauli word $O$ let $O_j$ be its translates.
In either limiting even state the expectation of
$O_0^\dagger O_n$ tends to zero. To see this, in
Majoranas the two exterior prefixes cancel except
for a string including both $x_j$ and $y_j$ at every
intervening site. The vacuum of (27) factors on these
two species for even words and vanishes for an odd
number of either species by Wick's rule. The slow
factor has modulus at most one. The active factor
is a Pfaffian of the real covariance $\Gamma$ on
a set $I$ containing an interval of length $n-O(1)$
and differing from it by only bounded end pieces.
The infinite pure covariance satisfies
$\Gamma\Gamma^t=I_{\rm op}$. For distinct $i,j$ its
entry has magnitude $2/(\pi|i-j|)$ at odd distance,
zero at even distance, by integrating the half-circle
Fourier vacuum. Consequently
$$
 |\operatorname{Pf}\Gamma_I|^4
   =\det(I_{\rm op}-\Gamma_{I,I^c}\Gamma_{I,I^c}^t)
   \le\exp\!\left(-\sum_{i\in I,j\notin I}|\Gamma_{ij}|^2\right).
$$
The sum diverges at least logarithmically by taking
pairs across one end, with at least a constant times
$r$ pairs for each sufficiently large odd distance
$r\le n/2$. This proves the decay. Apply Cauchy–Schwarz
to the average of $M$ translates in the **original**
state. Its expectation is $\langle O\rangle$ by
translation invariance. Its mean square has an even
limit for fixed $M$, tending to zero as $M\to\infty$
by the just-proved decay. This eliminates the odd
part. A fixed interval has a finite Pauli basis, proving
the claimed trace-norm convergence.

## Entropy on growing intervals

We detail how the [restricted covariance proof](../d8_scaling_20261218/ENTROPY.md)
applies to each outcome. Take two independent even
copies, combine corresponding Majoranas into complex
fermions, and compute the entropy on the doubled
interval. It is twice the original outcome entropy,
since even product states restrict to ordinary tensor
products in an ordering grouped by copy. Mixing the
copies at each site is a change of basis within the
doubled interval. The doubled reference is a filled
complex sea. Its particle and hole excitation number
is the sum of the two original excitation numbers,
since each pair of equal-energy Majorana oscillators
is unitarily recombined into a particle and a hole.

For the active chain the doubled negative projector
is a half-circle indicator, with two rank-one jumps
in one-site momentum. At $\tau=0$ the alternating
slow sign can also be gauged to a uniform chain by
Majorana signs, preserving the seam since $4\mid L$.
It contributes two more jumps. At $\tau\ne0$ the
two-site slow symbol has nonzero gap, hence analytic
projector and bounded entropy. More explicitly, for
each uniform species the [free determinant and tail
argument](../d8_microscopic_matching_20261207/FREE_ENTROPY.md)
gives $(1/3+o(1))\log\ell$ in the doubled sea and
$\operatorname{Tr}\sqrt{C(1-C)}=O(\log\ell)$ for
the restricted infinite covariance $C$. Its counting
symbol has precisely the two scalar endpoint jumps,
and is strictly accretive after rotation for counting
angle of magnitude less than $\pi$. For the analytic
species the cross-interval covariance has bounded
trace norm by summing the exponentially small entries
over the two cuts. Its entropy is bounded since binary
entropy is bounded by a constant times $\sqrt{x(1-x)}$.
The gauge and ordering can be performed separately
for the species in the doubled interval. The free
entropies add there. Trim at most two endpoint sites
for full cells, at bounded entropy cost.

All projector symbols have bounded variation. The grid
comparison in step 2 of the restricted covariance proof
therefore gives $O_\tau(\ell/L)$ in trace norm on this
sample. In step 3 the summed local excitation weight is
$O_\tau(\ell\eta)$ by (31) and two-site invariance, which
is sufficient also after the sign gauge. It tends to
zero under (28). In particular the modes with restricted
eigenvalues between $\xi$ and $1-\xi$ have excitation
probability $O_\tau(\ell\eta/\xi)$ on their normalized
particle and hole spans. There are $O_\xi(\log\ell)$
such modes. Entropy continuity on them and the minority
occupation bound on the tails in that proof give the
free logarithmic coefficient, first at fixed $\xi$ and
then as $\xi\downarrow0$. This uses evenness, with no
number symmetry assumption on the measured state.

Halve the doubled coefficients. Forming the two-outcome
mixture changes the weighted entropy by at most $\log2$.
The trace-norm estimate after (29) changes it by $o(1)$
by entropy continuity, since $\ell^2/R\to0$. Reversing
the parity average costs at most $\log2$. This proves
(28) for the physical spin interval.

Codex GPT-6, 2026-12-19. Analytic, using the linked free
determinant result. No independent review.
