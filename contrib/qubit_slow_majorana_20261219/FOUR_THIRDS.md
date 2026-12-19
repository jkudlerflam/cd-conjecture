# Longer continuum and spectral windows for the slow qubit mode

**[Proved.]** For the physical qubit Hamiltonian of
[(101)](CONTINUUM.md), in any invariant thermodynamic
ground representation with $p=|g|\to0$,
$\lambda=\log(1/p)$ and $\gamma=p^2\lambda$, one has
$$
 \Delta_{\rm spin}
          \le C\left(p^2/\lambda^{1/3}+|h|\right) .             \tag{138}
$$
This bounds the gap to positive spectrum, allowing
ground degeneracy. The continuum packet correlations,
dispersion and positive spectral weight statements of
(101)–(103) now hold throughout
$$
           1\ll R\ll\lambda^{4/3},\qquad hR/\gamma\to m .       \tag{139}
$$
In particular the two-particle threshold of the limiting
even theory is $8|m|$ in units $\gamma/R$. These limits
do not settle gaplessness at fixed couplings.

## Moving packets through the averaged estimate

First take $|h|\le C p^2$ and use $A=\lambda^{1/3}$,
$b=A^{-2}$, $P_b={\bf1}_{[0,b\gamma]}(G)$ of
[(129)](ROTATED.md). All packets in the following
words have bounded Euclidean norms, support in
$|j|\le\lambda^5/2$ and stride-two difference
$O(1/\lambda)$ after the gauge. The word lengths are
bounded. For $2\le l\le A^2$ we claim
$$
             \|P_b Z_1 Y_l(c) Z_2\psi_\sigma\|\le C/A .        \tag{140}
$$
When $Z_2=I$ this is [(137)](CLOSED.md) with (133).
Move the remaining linear fields to the left by the
[graded overlap calculation](OVERLAP.md#moving-the-remaining-factors).
For each extra anticommutator its parity replacement
costs $O(l/\lambda)=O(A^{-1})$. The resulting even
quadratics $V_{j,r}$ have at most a fixed number of
terms and their weights $w_j$ have bounded absolute
sum. Passing the sum through other packets costs
$O(\lambda^{-1/2})$ since each site amplitude satisfies
that bound by telescoping squared moduli in steps
of two. The remote sign polynomial can also be moved
to the left, using the $O(\lambda^{-5})$ error of
the incoming sign vector.

Replace $V_{j,r}$ by its stride-two average over
$H_0=\lceil A^2\rceil$ translates. The cost is
$O(H_0/\lambda)$ in the weighted sum by the variation
bound on $w$. On $\Omega$ the squared norm of each
such average is $O(A^{-2})$. To verify it, use the
same $N\sim\lambda^4$ ring and even translation
average as in (135). The support diameter
$O(H_0+l)$ costs $O(A^2/N)$ on crossing the seam.
In the measured state the Wick error for each
bounded-degree word is $O(\sqrt{d_{\rm exc}})=O(A^{-2})$
by (133). In passing from detuned to massless Wick
contractions, their differences are bounded by
$C(1+\log\lambda)/\lambda$ by the two-site Fourier
sum in [(127)](LONGER.md), now with
$|\tau|=|h|/\gamma=O(1/\lambda)$. This is also
$O(A^{-2})$. The normalized average costs no growing
absolute coefficient sum in these two errors.
In either massless vacuum the mean of $V_{j,r}$
is zero by the opposite-offset identity of
[the cubic calculation](CUBIC.md#both-free-states).
The connected terms have two cross contractions
with uniformly bounded square sums over the stride
by orthogonality of the covariance, giving $O(1/H_0)$
as in [RATE](RATE.md#overlap-and-summation). This proves
the squared bound. Use the absolute weight sum and
the triangle inequality for (140). For the kernel
tail $l>A^2$ use (117), giving another $O(A^{-1})$.

## Returning to the generator

For the derivation $\mathcal L_\sigma$ of
[(118)](RATE.md#generator-and-positive-spectrum),
set $a_p=p^2/A$. The improved estimates are
$$
 \begin{split}
   \|(I-P_b)W\psi_\sigma\|&\le C/A,\\
   \|G P_b W\psi_\sigma-P_b(\mathcal L_\sigma W)\psi_\sigma\|
                                                   &\le C a_p .
 \end{split}                                                    \tag{141}
$$
Indeed the bound before narrowing the spectral
projection in [(98)](GENERATOR.md#evaluating-on-the-two-vectors)
is $\|G P W\psi_\sigma\|\le C p^2$ for these words.
Divide by $\gamma b=p^2 A$ and add the negligible
weight outside $P$. The derivation comparison
(99)–(100) has error $O(p^2\log(2+\lambda)/\lambda)$
before replacing the sign and bounding the paired
cubic, since each derivative is $O(1/\lambda)$.
The sign replacement costs $O(p^2/\sqrt\lambda)$
by (79) and the Lipschitz bound on $d_*$ at zero.
For the paired cubic use (140), including all factors
on either side. Its prefactor is $O(p^2)$, so the
error is $O(a_p)$. The incoming generator costs
$O(p^2/\lambda)$. This proves (141).

For (139), use (101) for $R\le\lambda$. For
$R\ge\lambda$ in the stated regime the test packets
including at bounded continuum times satisfy (141).
Divide its second bound by $\gamma/R$ to obtain
$O(R/\lambda^{4/3})=o(1)$, exactly the propagation
and positive-energy input to (101)–(103).

Finally the [gap test](RATE.md#generator-and-positive-spectrum)
works with $a_p$ in place of the error there. Explicitly,
on sequences with $h=o(p^2)$ take packet lengths
$R,M_0 R$ with $R=\kappa\gamma/(a_p+|h|)$,
$M_0>2$ fixed and $\kappa>0$ small and fixed.
Then $R/\lambda\to\infty$ and $R\le\kappa\lambda^{4/3}$.
The two vectors of [(97)](GENERATOR.md#positive-spectral-weight-below-the-quadratic-scale)
with the present $P_b$ have norms tending to $1/\sqrt2$.
Equation (141) bounds their generator norms by
$C(\gamma/R+a_p+|h|)$ and the off-diagonal
generator matrix element from below by
$c\gamma/R-C(a_p+|h|)$, with the bump on the
longer support costing the fraction $1/M_0$ of
the leading term. The constants may be fixed before
$\kappa$ since the derivative bounds in (141)
eventually hold with common constants. Take $\kappa$
small and apply (72) to obtain (138). On subsequences
with $|h|/p^2$ bounded below, the earlier (71)
suffices. This proves the uniform assertion by
subsequence contradiction.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
