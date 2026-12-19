# Thermal and spectral crossover through the coupling scale

**[Proved.]** Take [the second-order hypotheses (14)](SECOND.md).
Write $u=|t|$ and let $q$ run over the distinct original
zero momenta. On each zero space form the Hermitian pencil
$$
       L_q(z)=z D_q+M_q,\qquad
       D_q=h'(q)|_{\ker h(q)},\quad M_q=m(q)|_{\ker h(q)}
                                                               \tag{20}
$$
using compressions. Each $D_q$ is invertible. For results
at $T\ll u$ or $Ju\to\infty$ assume that every **real**
root of each pencil is transverse, meaning that $D_q$
compressed to $\ker L_q(z)$ there is invertible. This
includes no real roots, and is automatic if every $D_q$
is definite. Let $w_i$ be all eigenvalues of these latter
compressions with multiplicities.

## Statement

Use per-cell thermodynamic free energies, assuming their
existence. For $T\downarrow0$ with $t/T\to b$ finite,
$$
 {f_K(0)-f_K(T)\over T^2}\longrightarrow
 {1\over4\pi}\sum_q\int_{\mathbb R}
    \operatorname{tr}\log\!\left(I+e^{-|xD_q+bM_q|}\right)\,dx .
                                                               \tag{21}
$$
For $u^{11/10}\ll T\ll u$ with transverse pencils, the
limit is
$$
                     {\pi\over24}\sum_i |w_i|^{-1}.             \tag{22}
$$
For an empty list the limit is zero. In (22) both
one-sided entropy densities divided by $T$ tend to
twice this constant. In (21), denoting the right side by
$F(b)$, the corresponding limit is $2 F(b)-b F'(b)$.

For $J\to\infty$, $Ju^{11/10}\to0$ compare
$$
              J(K-J e_K),\qquad J(Y-J e_Y).                   \tag{23}
$$
If $Ju$ is unbounded impose the transverse hypothesis.
The ordered levels of (23) agree to $o(1)$ at all
indices where either list is below any fixed bound.
Their exponential traces at each fixed negative exponent
differ by $o(1)$. This compares the actual spin sectors
including the mesh offsets. There is no replacement
of $Y$ by the original chain at $Ju$ of order one.
The centre $e_Y+t^2 B_2$ also works for $K$.

## One-particle estimates

At $k=q+x$ the soft cluster of $Y$ is represented
on the fixed kernel in a smooth local frame by
$$
                xD_q+t M_q+O((|x|+u)^2).
$$
Indeed isolate the cluster by a fixed resolvent contour
and orthonormalize the projected original frame. Derivatives
of that frame against the original symbol vanish on
compression at the zero. The gapped eigenvalues stay
away from zero. Outside $|x|\le C u$ the small absolute
energies are bounded below by $c|x|$ by transversality
at $t=0$, taking $C$ sufficiently large. Inside, if
the pencils are transverse, the small absolute energies
are bounded below by
$$
         c\min\left(u,\ \min_{z:\det L_q(z)=0}|x-t z|\right)
                                                         -C' u^2
$$
using only real roots. This follows by the same cluster
compression applied to the linear pencil at each real
root. The number of mesh modes with energy through $a$
is therefore at most $C(1+J(a+u^2))$ in either twist.
Without the pencil hypothesis one has $C(1+J(a+u))$.

For $Y$ the free drop is the [absolute-energy
integral](LIMITS.md#thermal-limit). For bounded $t/T$
rescaling $x$ by $T$ gives (21) by the first expansion
and an integrable exponential bound off the inner arcs.
If $T/u\to0$ and $u^2/T\to0$, rescale about each real
root using $x=t z+T y$. The surviving energies over $T$
have limit $|y w_i|$ with multiplicities. The previous
lower bound controls the tails, with the region away
from the real roots inside the arcs contributing at most
$O((u/T)e^{-c u/T})$ in (22) units. This proves (22)
for $Y$ by the elementary Fermi integral.
## Spin comparison

Use (15) and the two sea estimates, so that $J\mathcal E$
differs from the mean of $Y-J e_Y$ by at most $C/J$.
For any $\theta\to0$ with $\theta\ge C p^{1/5}$ and
$p=u+1/J$ it follows that, in quadratic forms,
$$
 (1-\theta)(Y-J e_Y)-B
     \ \le U K U^\dagger-J(e_Y+t^2 B_2)
     \ \le (1+\theta)(Y-J e_Y)+B ,
 \qquad B=C(Jp^{11/5}/\theta+\theta/J).
                                                               \tag{24}
$$
Take $\theta$ tending to zero slowly enough that
$u^{11/5}/(\theta T^2)\to0$ after the thermodynamic
limit. The two comparison temperatures $T/(1\pm\theta)$
give (21) and (22) unchanged. Concavity in temperature
at fixed coupling gives the entropy claims by taking
secants at $(1\pm a)T$ followed by $a\downarrow0$.
The function $F$ is differentiable even if a pencil
has a multiple root. At fixed $b$ the integrand is
smooth in $b$ off the finitely many zero points in
$x$, locally Lipschitz everywhere with bounded derivative
on bounded sets and exponentially decreasing derivative
bounds for large $|x|$ on compact $b$ intervals. This
also proves the formula at $b=0$.

For (23) choose $\theta$ slowly enough that $JB\to0$,
possible since $J^2 p^{11/5}\to0$. The sea quadrature
gives a uniform lower bound after centering in (23) in
both sectors. The mesh counts above give a uniform bound
on the full exponential trace at each fixed negative
exponent. Indeed the number of modes through energy
$a/J$ is $O(1+a)$ and dropping parity restrictions only
increases each mesh trace. This uses $Ju^2\to0$ and,
without the pencil condition, bounded $Ju$. Eigenvalue
comparison in (24) gives the ordered assertion and the
exponential trace comparison, using the bounded trace
at half the exponent for uniform tails. If all roots
disappear there need not be physical levels in every
bounded window. The statement still counts whichever
levels are present there. Equation (16) permits the
given change of centre.

## Interacting qubit illustration

Use [the Ising chain with a ZZ term](RESPONSE.md#a-qubit-example-with-a-genuine-quartic-perturbation)
and $h=\eta g$ with fixed real $\eta$, taking $t=g$.
Here the two limiting energies in (21) have common
absolute value
$$
                2\sqrt{x^2+b^2(\eta-16/(3\pi))^2}.
$$
Thus at $|g|^{11/10}\ll T\ll |g|$ the normalized drop
tends to zero for $\eta\ne16/(3\pi)$ and to $\pi/24$
for $\eta=16/(3\pi)$. On the latter line (23) compares
the centred levels directly with the original critical
Ising ring to $o(1)$ for $J|g|^{11/10}\to0$. Indeed
the corrected polynomial still vanishes at zero and
is the original polynomial times a smooth factor
$1+O(|g|)$ in every fixed derivative norm. The seam
vacuum parities can be followed continuously, with the
original zero mode kept at zero. The difference of
quadrature errors in each total sea energy is
$O(|g|/J)$ by the derivative variation of the difference
of absolute dispersions. The relative excitation errors
are $O(|g|)$, so the same level and trace tests apply.
This comparison reaches $J|g|\to\infty$ in its stated
regime. It makes no fixed-coupling criticality claim.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
