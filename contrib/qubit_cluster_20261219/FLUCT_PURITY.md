# Purity of the occupied fluctuation field and remote measurements

**[Proved.]** Assume [the occupied qubit fluctuation hypotheses](FLUCT_WEYL.md),
including near attractive coexistence, with $t\to0$ and
$\lambda\to0$. The same statement holds for the symmetric
gas with the stated pressure precision. Let $I$ be any
fixed interval of positive length in coordinates of mesh
$\lambda/Z$. Let $E_\lambda$ be an arbitrary positive
contraction on sites whose **scaled distance** from $I$
tends to infinity. For the state selected by this effect
without normalization, take the local occupied diagonal
count blocks and delete the constant at each count as
in (FQ2). Write $T_{j,E}$ for the resulting substates
and $a_E=\sum_{j\in D}\operatorname{Tr}T_{j,E}$. Then
$$
 \sum_{j\in D}\left\|T_{j,E}-
         \frac{a_E}{a_D}T_j\right\|_1=o(1),\qquad
      a_D=\sum_{j\in D}\operatorname{Tr}T_j .                     \tag{FU1}
$$
Use zero at $a_D=0$. There is no lower probability requirement
on the effect. In particular any bounded remote test has
vanishing connected correlation with **all** local bounded
number-conserving tests inside this branch, in weighted
form. This includes remote tests that can see the number
phase. The effect need not preserve number. For real
contractions use linearity, and split complex contractions
into real and imaginary parts.

The argument is about purity on a limiting algebra. The
interval state itself need not be pure.

## The algebra on the line

Take a subsequence with converging parameters and positive
limiting occupied weight $a_*$. Use real compactly supported
step tests $F,G$ on the line with $\int G=0$. For a fixed
bounded interval $J$ containing their supports, let $c_J$
be the average of $F$ on $J$. Use the number-conserving
unitary which is the exponential of $i$ times
$$
 \frac{c_J}{\sqrt p}\,\frac{N_J-Zp|J|}{\sqrt Z}
          + L_{\lambda,J}(F-c_J1_J,G),                          \tag{FU2}
$$
with $L$ the local matrix of [the Weyl proof](FLUCT_WEYL.md#a-single-number-conserving-test-with-two-descriptions).
Use the fixed scaled length of $J$. Any finite word in
these unitaries and their adjoints, in a larger containing
interval $K$, on the occupied branch, has limiting normalized
expectation given by the Weyl relations
$$
 W(F,G)W(F',G')=
   e^{-i(\langle F,G'\rangle-\langle G,F'\rangle)}
                     W(F+F',G+G')
$$
and the state
$$
                 \phi(W(F,G))=e^{-(S_+(F)+S_-(G))/2}.            \tag{FU3}
$$
Take the limiting parameters at $t=0$ here.

Indeed fix a typical count on $K$ with centred value $x$
in a compact set. In its excitation representation the
constant scalar of (FU2) tends to
$x\int F/(\sqrt{p^*}|K|)$ with the same varying $x$ on
both sides. The fraction of lattice sites differs from
$|J|/|K|$ by $O(\lambda/Z)$. The vector from the first term
is the mean-subtracted $c_J1_J$ on $K$, and the local $L$
adds $F-c_J1_J+iG$. The resulting excitation Weyl action
therefore uses $P_{K,\perp}F,G$. This follows by the power
estimate in the proof of (FW1), uniformly on bounded initial
excitation sectors, with the same conclusion for finite
products by strong convergence and unitarity. Lattice
discretizations on the two intervals converge to the
same embedded test. Since $\int G=0$, projection of $F$
does not change the symplectic form above. Integrating
the scalar and the Weyl expectations in (FQ2) restores
the removed constant of $F$ exactly as in (FW1). Tightness
disposes of large $|x|$ and finite-rank approximation of
the limiting trace states justifies the strong test limit.
This proves the word assertion, including for different
choices of $J$ in the same word.

Here one may always select by the label on $K$. When
replacing an effect-tested word supported on a smaller
interval by one with this label, the two projections
differ on probability $o(1)$ by branch agreement.
An insertion on the state vector side therefore costs
$o(1)$ by Cauchy-Schwarz. Effects outside $K$ commute
with all these operations. In a fixed total sector on
$K$ one uses the full boson embedding, extending local
operators as written on Fock space. Compression back
to spins is made after the word, so positivity of the
squared norm of a linear combination is preserved.

## Irreducibility at zero temperature

At $t=0$ write $s(q)=hq^2/E(q)$ with even extension.
The two multipliers in (FU3) are $s$ and $1/s$. In the
ordinary Fock vacuum over complex $L^2(\mathbb R)$ realize
the test by the one-particle vector
$$
           s(D)^{1/2}F+i s(D)^{-1/2}G ,
$$
where $D$ here denotes the Fourier variable. The covariance
and symplectic form are exactly the ones above, since
the multipliers preserve real functions and their product
in the crossed pairing is one. This real-linear set of
vectors is dense in complex $L^2$ as a real space.
For the first component the multiplier is bounded and
nonzero almost everywhere. For the second, approximate
real targets first by smooth Fourier data supported away
from zero and infinity with the real-function symmetry.
Multiplying by $\sqrt s$ gives a real Schwartz preimage
of mean zero. Cut it off at large radius and correct the
integral with a fixed compact bump. The error tends to
zero in $L^2$ and in first absolute weighted $L^1$.
This suffices after applying $1/\sqrt s$ since on a
mean-zero error $g$ one has
$|\widehat g(q)|\le |q|\int |xg(x)|\,dx$. Approximate
on fixed compact sets by steps preserving the integral.
All approximations can use rational partitions with
rational values and zero integral where required.

These Weyl operators have scalar commutant. Indeed strong
continuity extends commutation to all displacement vectors.
An operator commuting with every displacement takes the
vacuum into the joint annihilation kernel: differentiate
the two one-parameter displacements per real mode on the
vacuum, or test the derivatives against finite-particle
vectors. This kernel consists of multiples of the vacuum.
The coherent vectors span a dense space by their power
series, so the operator is scalar. In particular any
positive functional $\psi$ dominated by $\phi$ on squared
words is a scalar multiple of $\phi$. On the span of
word vectors $A\Omega$ the form
$\psi(A^\dagger B)$ is well-defined and bounded by
Cauchy-Schwarz and domination. Its representing positive
contraction commutes with the word action by associativity.
This proves the assertion directly.

## Selection by a remote effect

Take a further subsequence for the expectations with $E_\lambda$
inserted, normalized by the **original** occupied probability.
Do this diagonally on a countable dense set of step words,
including any fixed tests under consideration. Each word
uses the occupied label on a containing interval, with
asymptotically immaterial choice as above. On finite sums
of squared words the limits are positive and dominated
by (FU3), since eventually $E_\lambda$ acts outside that
interval. Thus the resulting functional is a multiple
of (FU3) with coefficient the subsequential limit of
$a_E/a_D$. In particular all occupied tests in (FW1)
have this proportionality. The loss at zero limiting
occupied weight is at most twice that weight before
normalizing.

For the upgrade to (FU1), repeat the vector argument in
[(FQ3)](FLUCT_STATE.md#a-vector-estimate-before-taking-norms)
on a fixed-size parent enclosing the sample. For $E_\lambda$
apply its square root on the exterior purification space
before taking the parent marginal and averaging its number.
Averaging the parent here preserves the selected local
diagonal blocks. The same difference bound holds, since
one may construct the vectors by applying this contraction
to the original vectors, leaving the parent count label
untouched. All positive mass, projection and classifier
bounds used for compactness are dominated by the original
ones. Hence selected occupied histograms are relatively
compact in $L^1$ of trace class. Their only possible limits
are the stated multiples of the unselected ones by the
Fourier and Weyl tests. This proves (FU1), including
uniformity over arbitrary choices of effects at diverging
scaled distances.

For physical spins, (FU2) is tested after the moving gauge
in the zero-or-one embedding. Its word expectations require
only the original fixed-interval number-averaged states
(FQ2). The vector difference argument for a selected
physical substate can use the gas parent purification even
when the physical comparison controls the parent alone.
Indeed the two unselected parent states embedded on the
same Fock space admit purifications within $o(1)$ in norm
by trace comparison. To see this directly, use their
positive square roots as Hilbert-Schmidt vectors. For
positive trace-class $A,B$ put $X=\sqrt A-\sqrt B$.
Testing $A-B=\sqrt A X+X\sqrt B$ against the sign of $X$
gives
$$
 \|A-B\|_1\ge\operatorname{Tr}|X|(\sqrt A+\sqrt B)
                      \ge\operatorname{Tr} X^2,
$$
where the last inequality follows in the eigenbasis of
$X$. Any purification of the physical parent is obtained
from its square-root purification by an isometry on the
auxiliary support, by matching Schmidt vectors. Thus its
exterior effect can be pulled back to an auxiliary
contraction, extended by zero, and used on the gas
purification too. The resulting selected parent states
are within $o(1)$ in trace norm, sufficient for $L^1$
compactness after local number measurement. This avoids
requiring a microscopic trace comparison on the diverging
separation itself.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
