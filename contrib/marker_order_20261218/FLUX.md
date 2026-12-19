# The material twist costs stretched exponentially little

## Result

**[Proved]** Use the [literal six-state trimer](../d6_trimer_20261218/README.md)
and the hypotheses and independent thresholds on $t,L$ of
[the ring theorem](RINGS.md), with $b=n+3\mid L$ and $\tau=h^2t^{20}$.
Put a uniform flux $\phi$ on the conserved material
$M=\#\{W,A,B,X\}$. In the physical bond multiply precisely
the right walks $C d\to d C$, $C=A,B,X$ and $d=0,1$, by
$e^{i\phi/L}$ and use the conjugate on the reverse walks.
All other terms leave the material mask unchanged. This is
gauge equivalent to placing the entire twist on one cut.

Write $\mathcal H_\phi$ for this Hamiltonian, $E_\phi$ for
its unrestricted minimum, and $N_\phi(P,x)$ for the number of
eigenvalues **in absolute energy** at most $x$ in translation
momentum $P$. For constants $a,c,C>0$ independent of $t,L$
and the fluxes, set $\epsilon_L=C\tau e^{-a\sqrt L}$. Then
$$
  N_\phi(P,x)\le N_\psi(P,x+\epsilon_L),\qquad
          x\le E_\phi+c\tau,\quad \phi,\psi\in\mathbb R .          \tag{1}
$$
The same statement holds with carrier parity fixed. Fluxes
can be interchanged. In particular $|E_\phi-E_\psi|\le\epsilon_L$.
Uniform gauge is important for the comparison at fixed momentum.

Every normalized eigenvector $v$ in that low window satisfies
$$
 |\langle v,\partial_\phi\mathcal H_\phi\,v\rangle|
     \le\epsilon_L,\qquad
 E_{\phi+s}+E_{\phi-s}-2E_\phi\le\epsilon_L s^2.                  \tag{2}
$$
Thus at a flux minimum the energy stiffness defined by
$L\,\partial_\phi^2E_\phi$ tends to zero wherever the derivative
exists, and the corresponding symmetric finite difference
bound works also without differentiability. The second inequality
is one-sided at a general flux. These results concern material
transport. They allow dispersing neutral data modes and do not
prove criticality.

## A uniform starting estimate by interpolation

Let $N$ count carriers and $G_\phi=\mathcal H_\phi-E_\phi$.
At each multiple of $2\pi$ the Hamiltonian is conjugate to the
untwisted one by a power of
$\exp(2\pi i\sum_{j=1}^L j M_j/L)$, which commutes with every
indicator test and $N$. Accordingly the [carrier bound](CARRIERS.md)
gives $N\le C(G_{2\pi k}+\tau L)$ as a quadratic form. Interpolate
between consecutive multiples surrounding $\phi$, using weights
$1-u,u$ for $u=(\phi-2\pi k)/(2\pi)$. Denote the corresponding
combination of $G_{2\pi k},G_{2\pi(k+1)}$ by $\bar G$. Then
$$
  -C N/L^2\ \le\ \mathcal H_\phi-E_0-\bar G\ \le\ C N/L^2,
   \qquad N\le C(\bar G+\tau L).                                 \tag{3}
$$
Indeed the linear interpolation error of the phase is at most
$C/L^2$. Each walk's absolute quadratic form is bounded by its
bounded coefficient times the sum of its two endpoint probabilities,
and each endpoint needs a carrier on the bond. Hence $E_\phi\ge
E_0-C\tau/L$. Conversely interpolate the two fluxes $\phi-2\pi(k+1)$
and $\phi-2\pi k$ to zero and use an untwisted ground vector.
Both endpoints have minimum $E_\phi$ and the same error estimate
on that vector gives $E_\phi\le E_0+C\tau/L$. In particular
$$
 G_\phi\ge(1-C/L^2)\bar G-C\tau/L,\qquad
              N\le C(G_\phi+\tau L).                             \tag{4}
$$

Both endpoints obey the [material gap](CHARGE.md), so the
whole low subspace has $M=M_0=3L/b$ for a sufficiently small
window. On this sector take the bond heights $H(j)$ and periodic
templates $h_p(j)+z$ of that proof. Let $d$ be the least fraction
of disagreeing heights on the entire ring. All heights are now
periodic. Fix small $\delta$ as in the
[momentum proof](MOMENTA.md), decreasing it if needed.

Compression to $d\ge3\delta$ costs at least $c_1\tau$ for
$G_\phi$. In fact at flux zero use the height-interval compression
of [the charge proof](CHARGE.md) on dyadic children with
$L/8<R\le L/4$ and the covering argument in the
[momentum proof](MOMENTA.md). The templates include the vertical
shift, have separation at least $1/(2b)$ on overlaps, and a walk
changes just one height up to a common shift. These are exactly
the two properties used in that covering. Both integer-flux
endpoints satisfy this compression since their gauges are diagonal.
Equation (4) transfers it to $\phi$, reducing the constant.

## A low-energy tail estimate in height distance

Take $Q_\phi=1_{[0,c\tau]}(G_\phi)$, decreasing $c$ below
$c_1/2$ and the material gap. For a ramp $f$ of $d$ ending
by $4\delta$ one can arrange
$$
  \|f Q_\phi\|^2+
  \tau^{-1}\|Q_\phi f G_\phi f Q_\phi\|\le C e^{-a\sqrt L},
   \qquad f|_{d\ge4\delta}=1.                                   \tag{5}
$$
For clarity, place ramps of width $w=K/\sqrt L$ with starts
$3\delta+2(j-1)w$ up to the last one ending by $4\delta$.
Let $f_0=1$. Bound the supremum $Z_j$ of the energy of $f_j v$
over unit vectors $v$ in the range of $Q_\phi$. The compression
bounds $\|f_j Q_\phi\|^2\le Z_j/(c_1\tau)$ for $j\ge1$.
The contribution $\operatorname{Re}\langle f_jv,f_j G_\phi v\rangle$
is therefore at most $Z_j/2$. Each walk changing $f_j$ has
$f_{j-1}=1$ at both ends and changes $f_j$ by at most $1/(wL)$.
Use (4) on $f_{j-1}v$ for the double commutator to obtain
$$
 Z_j/2 \le C(wL)^{-2}
         (Z_{j-1}+\tau L\|f_{j-1}Q_\phi\|^2).
$$
As in the momentum proof, a large fixed $K$ gives geometric
decay through order $\sqrt L$ ramps. For the last ramp $f$,
(4) also gives $\langle fv,Nfv\rangle\le C\tau L e^{-a\sqrt L}$.

## Unwinding the flux on the high-probability configurations

On $d<5\delta$ choose the unique closest template $T=h_p+z$.
The diagonal observable
$$
       D=\frac1{bL}\sum_{j=1}^L (T(j)-H(j))                       \tag{6}
$$
is independent of the height origin. Set it to zero on the rest
of the ring basis, including other material counts. It commutes
with translation since translation just permutes the bonds
and can add a common shift to heights and template. Its absolute
value is at most $C L$ since the two profiles agree somewhere
and their increments are bounded.

For a right walk between two configurations in $d<5\delta$,
$D$ increases by **exactly $1/L$**. Keep the same lift and
decrease the height at the crossed bond alone by $b$. The
template cannot change since the two minimizing errors sum to
less than $10\delta L$ and distinct templates differ on at least
$L/(2b)$ bonds. This works at the seam too. Resetting $H(0)=0$
there adds a common shift, which cancels from (6).

Thus $V_s=e^{isD}$ commutes with translation and carrier parity,
and
$$
           V_s^\dagger \mathcal H_{\phi+s} V_s-\mathcal H_\phi    \tag{7}
$$
vanishes entrywise except on walks with $f=1$ at both ends.
Indeed a remaining walk has at least one end at $d\ge5\delta$
and the other at $d\ge5\delta-1/L$. Here and below only matrix
elements in the sector $M=M_0$ are needed. With no restriction
on $s$, each remaining phase difference is at most two. The
absolute expectation on any unit vector in the low subspace
is bounded by $C\langle fv,Nfv\rangle\le\epsilon_L$, absorbing
polynomial factors by decreasing $a$. Applying the variational
principle to the image of the entire counted subspace gives (1).

The derivative of (7) at zero differs from
$\partial_\phi\mathcal H_\phi$ by a commutator whose expectation
in an eigenvector vanishes. The derivative of every remaining
phase costs at most $CL$. The symmetric second difference costs
at most $C L^2 s^2$, by $|2\cos x-2|\le x^2$. Apply the first
estimate to any low eigenvector and the second to an unrestricted
ground vector with the two trial states $V_{\pm s}v$. The same
tail bound with a further decrease of $a$ proves (2).

## Provenance

Codex (GPT-6), 2026-12-19. Analytic argument. No spectral gap in
the neutral sector or assumption about level crossings is used.
The large gauge relating $\phi$ and $\phi+2\pi$ may change
momentum. It is distinct from the translation-invariant comparison
unitary (6) on the localized subspace.

As a finite sign and seam test, run `python3 flux.py` in this
directory with standard Python 3 (about three seconds).
The [script](flux.py) examines all $\binom{20}{12}$ masks at
$b=5$ and uses a radius of one height error, satisfying
$2\cdot1+1<L/b$. It finds 45 configurations in the test set
and 40 right-walk edges within it, two across the seam. Translation
preserves $bLD$ exactly and every such edge increases it by $b$.
The radius is for the gauge identity alone. This check does not
estimate a finite-ring localization probability.
