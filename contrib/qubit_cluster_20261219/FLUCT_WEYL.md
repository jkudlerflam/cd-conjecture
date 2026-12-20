# Joint count and quantum fluctuations on an occupied interval

**[Proved.]** Use [the qubit fluctuation hypotheses](FLUCT_FIELD.md)
in strict occupation or near attractive coexistence, for the
gas or physical qubits. Fix an interval $I=(0,l)$ in scaled
coordinates. Embed its site modes by normalized indicators of
equal cells in $I$ in the moving gauge, after undoing the known
site phases. At each count $j$ apply the [excitation isometry](FLUCT_MODES.md)
**on this interval**, deleting its constant mode. Write $T_j$
for the resulting positive operator including its probability,
on the bosonic Fock space of $L^2_0(I)$. Let $D$ select local
occupied counts as in (FF1), all counts in strict occupation.
Define
$$
 x_j=(j-Zpl)/\sqrt Z,\qquad
 W(f,g)=\exp i\big(b^\dagger(f+ig)+b(f+ig)\big)
$$
with $b$ antilinear, $f,g$ real mean-zero functions on $I$.
For real functions extended by zero write
$$
 \begin{aligned}
 S_+(v)&=\int_0^\infty|\widehat v(q)|^2
       \frac{h q^2}{E(q)}\coth\frac{E(q)}{2t}\,\frac{dq}{\pi},\\
 S_-(g)&=\int_0^\infty|\widehat g(q)|^2
       \frac{h q^2+2A}{E(q)}\coth\frac{E(q)}{2t}\,\frac{dq}{\pi}.
 \end{aligned}
$$
Here $Z,p,E,A,a$ are those of (FF1), and both hyperbolic
cotangent factors are one at zero temperature. Then for
each real $u$ and such $f,g$,
$$
 \sum_{j\in D}e^{iux_j}\operatorname{Tr}T_j W(f,g)
 = a\exp\!\left[-\tfrac12 S_+(u\sqrt p\,1_I+f)
               -\tfrac12 S_-(g)\right]+o(1).                    \tag{FW1}
$$
The right side uses actual parameters. The mean-zero condition
on $g$ is important at the origin. In particular the two
quadratures need different spectral weights.

## Concentration for the second quadrature

We first extend [(FG3)](FLUCT_GAP.md#many-disjoint-quadrature-tests)
on a block of scaled length $R$ in the gas. Use $k\ge cR$
disjoint translates, inside the central half of the block,
of a fixed bounded interval. On each take a real test $v_i$
and mean-zero real $g_i$ of bounded $L^2$ norms supported
there. Test $W(P_\perp v_i,g_i)$ with $P_\perp$ removing the
block constant. In the Gibbs reference the single-test
expectation is
$$
 \exp\!\left[-\tfrac12\sum_{j\ge1}
   \big(s_+(q_j)|\langle e_j,v_i\rangle|^2+
        s_-(q_j)|\langle e_j,g_i\rangle|^2\big)\right],           \tag{FW2}
$$
where $e_j$ are the normalized Neumann cosines, $q_j=\pi j/R$,
and $s_\pm$ are the multipliers in $S_\pm$ using the
reference temperature of (FG2). This follows from the same
one-mode thermal characteristic calculation, since the squeeze
multiplies the two quadratures by reciprocal factors and a
thermal state before squeezing is invariant under rotations.
The linear observables commute across copies. Indeed each
pair of crossed inner products is zero by disjointness
and the mean-zero condition. Consequently their joint
spectral law in the reference is a real Gaussian, using
(FW2) for arbitrary linear combinations.

For real coefficients $\alpha_i$ the variance of such a
combination is bounded by $C\sum_i|\alpha_i|^2$, uniformly
in $R$. The first multiplier is bounded. The second is at
most $C(1+q^{-2})$. For $g=\sum_i\alpha_i g_i$ one has
$$
 \sum_{j\ge1} q_j^{-2}|\langle e_j,g\rangle|^2
        =\int_0^R\left|\int_0^y g(x)\,dx\right|^2dy
                   \le C\sum_i|\alpha_i|^2
$$
by the sine basis and the disjoint primitives, each vanishing
off its own interval. Apply the Gaussian interpolation and
measured entropy bound of (FG3) to either component of the
average of the exponentials. In standard Gaussian coordinates
its Lipschitz constant is at most $C/\sqrt k$ by this covariance
bound. Here one measures the commuting family directly in
the full Fock space, using finite bins of the bounded average.
The full relative entropy in (FG2) is available. This avoids
assuming commutation after a mode cutoff. Hence the averaged
expectation in the limiting occupied state differs from the
average of (FW2) by $o(1)$ as $R\to\infty$ whenever the
limiting occupied weight is positive.

At zero limiting temperature lowering the reference temperature
from $R^{-1/2}$ to zero changes the exponents by $o(1)$
uniformly. The extra second multiplier is bounded by
$2R^{-1/2}/(hq^2)$ and the first is covered by (FG3).
For translates of fixed step functions, (FW2) now tends
uniformly to the line expression with $S_\pm$. Use
[(FF3)](FLUCT_FIELD.md#constant-mode-and-spatial-averaging)
on both terms. In the second reflected sum the product
$s_-(q)\widehat g(q)^2$ extends continuously to zero by
$\widehat g(0)=0$ and differentiability there, and likewise
with $|\widehat g|^2$. Both tails are integrable with
$O(q^{-2})$ decay. The bounds above also give continuity
in $L^2$ on this fixed interval, by the primitive estimate
or $|\widehat g(q)|\le C_l |q|\,\|g\|_2$ near zero.

## A single number-conserving test with two descriptions

For any fixed $l>0$ the local excitation mixture is relatively
compact in trace norm as in [the mode proof](FLUCT_MODES.md#compactness-and-entropy).
The interval length need not be dyadic. Use the tree of
[nearly equal integer halves](WEIGHTED.md#a-basis-from-interval-halves).
At every fixed resolution its Haar vectors converge in $L^2$
to their equal-division versions. The tail entropy sum
and probability bound of (FM3) still hold in the limsup
with $C_l M^{-1/4}$, since level sizes differ by at most
one site, there are $O_l(Z)$ leaves and the unit estimates
apply from $J$ to $2J$ sites. The square-root occupation
bound at the root follows from (WT3) and its proof with
the full orthogonal count. Thus finite-dimensional
projections to finitely many of these modes and bounded
occupation capture arbitrarily high mass, with their
ranges converging. In particular strong convergence of
bounded tests on this Fock space passes through the mixture.

Let $e_I$ be the normalized local constant and let $z$ be
the orthogonal projection of $f+ig$ onto lattice step vectors
on the interval. It is mean-zero. Consider
$$
  L_\lambda=\frac{d\Gamma_{\rm F}(|z\rangle\langle e_I|
                           +|e_I\rangle\langle z|)}
                        {\sqrt{Z p l}} .
$$
This observable commutes with local count, hence with its
label. First view it in the local excitation space at count
$j$. At bounded excitation number $r$, creation has factor
$\sqrt{(j-r)/(Zpl)}$ and annihilation has factor
$\sqrt{(j-r+1)/(Zpl)}$. On the occupied submixture
$j/(Zpl)\to1$ in probability by (FL3). Therefore the test
$e^{i L_\lambda}$ in the original state can replace $W(f,g)$
in (FW1) with error $o(1)$. For this exponential passage,
on $j\le CZ$ each step of a power increases the excitation
cutoff $r$ by at most one and has norm at most
$C'\sqrt{r+1}$ there. Sum the series first at bounded
initial excitation number, then use compactness.

Now put the interval in a much larger block of length
$S J$, $S/Z\to R$, as in [(FF2)](FLUCT_FIELD.md#block-to-quadrature).
Replace the local label by the occupied block label, with
vanishing error, and the centred count $x_j$ by the block
contrast as in [the constant-mode step](FLUCT_FIELD.md#constant-mode-and-spatial-averaging).
This second error vanishes in the successive limits of small
$\lambda$ and large $R$ by (FG1). Both replacements are
valid with the unitary test present, since the count
projections and both counts commute with $L_\lambda$.
Use the **sum** of $L_\lambda$ and $u$ times this contrast
in the exponential.

In block excitation coordinates its one-particle matrix
has zero constant-constant element. The local operator's
matrix sends the normalized block constant to
$\sqrt{r_I}\,z/\sqrt{Zpl}$ with $r_I$ the fraction occupied
by the interval in the block. Since $r_I\to l/R$ and
$n/S\to p^*$ on the block branch, multiplying by $\sqrt n$
gives limiting vector $f+ig$, translated to the copy
and extended by zero. The count contrast supplies in
addition $u\sqrt{p^*}\,P_\perp 1_I$ by (FF2).
On $r$ excitations the remaining number-preserving term
is bounded by $C r/\sqrt Z$. The same power argument
as in (FF2) applies at fixed $R$ since $r\le n$ and
$n/Z$ can be restricted to a bounded set. This gives
exactly the block Weyl test with these combined arguments.

Average over disjoint interior copies. The original test
has the same expectation at every translate by number
conservation and translation invariance up to phase.
Take first the block limit on subsequences with converging
parameters, then let $R$ increase. The concentration just
proved gives (FW1) with limiting parameters. Zero limiting
occupied weight follows by the label probability alone.
Continuity on the given parameter sets gives the result
with actual parameters. The physical interval trace comparison
[at this length](FLUCT_FIELD.md#transfer-to-physical-counts)
applies to the bounded number-conserving tests, after
the moving gauge, and gives the same conclusion.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
