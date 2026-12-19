# Physical qubit entropy beyond the logarithmic distance

**[Proved.]** Keep the assumptions of [the entropy
endpoint theorem](ENDPOINT.md), with $p=|g|\to0$,
$\lambda=\log(1/p)$, $\gamma=p^2\lambda$ and
$\tau=h/\gamma$ varying in a fixed compact interval.
The slow excitation density on each measured sample
is $O(\lambda^{-5/4})$. Consequently the physical
qubit interval entropy satisfies
$$
 S(\ell)=\frac16\log\ell+
        \frac16\log(1+\min\{\ell,1/|\tau|\})+o(\log\ell),
       \qquad 1\ll\ell\ll\lambda^{5/4}.                         \tag{126}
$$
As before $1/0=\infty$. At cancellation this gives
$1/3$ throughout the window. The assumptions include
an invariant thermodynamic ground state. There is no
claim about $\ell\to\infty$ at fixed $g$.

## A wider detuning interval for the single cubic

We need [(115)](RATE.md) only without extra packets,
but for $|\tau|\le C\lambda^{-3/4}$ and without a
stride condition on $c$. Keep the same $P_b$, support,
offset and norm assumptions. We verify the extension.

First [(109)](GRAM.md) still holds. Apply the Wick
comparison to the **detuned** vacuum in each measured
sign on the larger auxiliary ring of size of order
$\lambda^8$. In (110) take the annihilation part
after evolving the argument by the same massless
$\alpha_t$. The sum of squared norms over sites is
unchanged by an orthogonal transformation of the
argument basis. This uses linearity of the annihilation
projection alone. Even translation invariance still
gives the individual estimate. Thus (112) applies
with this vacuum.

To compare its Wick contractions with the massless
ones, the Gram bound for the difference of any
two-field contractions in (112) is
$$
                  C(1+\log\lambda)\lambda^{-3/4}.               \tag{127}
$$
Indeed in the two-site Fourier basis both propagators
on the arguments act by unitary matrices at each cell
momentum. Each evolved site vector therefore has norm
$O(N^{-1/2})$ per momentum. The covariance difference
has block norm $O(\min(1,|\tau|/|\cos k|))$. Factor it
by polar decomposition, assigning the square root of
its absolute value to each vector with the partial
isometry on the appropriate side. Both squared norms
after this operation are bounded by the grid mean of
that block bound times a constant. This is bounded
by (127) by summing the harmonic series on the grid.
The same estimate bounds an entry involving only one
position index. Expand the finite Wick products by
telescoping. In each difference use (127) once, with
bounded Gram bounds on all other factors. In particular
this extra error is $O(1/\sqrt\lambda)$, so the
anticommutator comparison and free averages proving
(109) are unchanged.

In (116) only the detuning derivative needs an
additional estimate. For $W(t)=\alpha_t(Y_l(c))$
its norm under $\delta_a=[\sum B_j,\,\cdot\,]$ is
at most $C\sqrt{1+t}$. To see this apply
$\alpha_{-t}$ after differentiating. On one-particle
coefficients the uniform and alternating derivatives
anticommute, so the conjugated derivative is the
uniform derivative multiplied by free propagation
at twice the time, with sign determined by the order
of conjugation. Its displacement coefficients have
absolute sum $O(\sqrt{1+t})$ by the same orthogonality
and tail estimate as in (116). Act on each of the
three fields of the original sum in turn. At every
fixed displacement the resulting odd packet has
bounded norm by support cardinality. The same bound
holds with the periodic signs of the gauge. The two
averages $T,L_0$ have bounded detuning derivatives.
Consequently the integrated additional error for
$A=\lambda^{1/4}$ is $O(|\tau| A^{3/2})=O(\lambda^{-3/8})$.
The proof up to the first case of (115) never used
the stride condition on $c$. This proves the extension,
also after summing with the kernel tail (117).

## Positive energy in three ranges

Return to $N\sim\lambda^4$ and the antiperiodic
annihilators $X=x(f)$ of (84), of energies $e>0$.
Write $\beta=(1+\log\lambda)\lambda^{-3/4}$ and
use the incoming vectors $\psi_\sigma$ of (98), with
the same definition for all bounded $\tau$. The
incoming norm error relative to $Q_\sigma\Omega$
is still $O(\lambda/\sqrt M)$ by (83). The measured
vector differs by $O(\beta)$ by [(121)](PRECISION.md).
For any spectral subprojection $P'\le P$,
$$
 \|(G/\gamma+e) P' X\psi_\sigma\|
   \le C(\beta e+\lambda^{-2})
              +\frac2\lambda\|P' C_f\psi_\sigma\|,
 \qquad C_f=\sum_j f_{j-1}\{x_j,R_j\}.                          \tag{128}
$$
The last operator is bounded uniformly in norm by
[(90)](GRADIENT.md). To verify (128), repeat (99)–(100)
for a single packet, retaining the actual derivative
bound $\|Df\|_2\le C(e+N^{-1/2})$. The cost of (68)
after division by $\gamma$ is $O(\|Df\|_2/\lambda)$,
and that of (88) and the integrated tail is smaller
than any inverse power. Both estimates apply for
bounded $\tau$ since $h/p$ stays bounded in $J$.
The replacement (96) costs
$O(\|Df\|_2\log(2+\lambda)/\lambda)$ and replacing
$2L_0$ by $\sigma z$ on the right costs
$O(\beta\|Df\|_2)$ by (121) with $z=2d_*(\tau)/\pi$.
The uniform detuning derivative is exact. The
ring-to-line error is $O(N^{-1/2})$ and
$\|G\psi_\sigma\|/\gamma=O(\lambda^{-2})$, giving
(128). Equations (83) and the incoming norm error
also bound $\|(I-P)X\psi_\sigma\|$ by $O(\lambda^{-5})$.

For $e\ge\lambda^{-3/4}$ use $P'=P$ and positivity.
The measured occupation is at most
$C(\beta^2+\lambda^{-2} e^{-2})$, including the
normalization since the probabilities are bounded
below. By the count $C(1+Ny)$ below $y$, the
contribution to the mean is $O(\lambda^{-5/4})$.

For $e<\lambda^{-3/4}$ the dispersion forces
$|\tau|\le C\lambda^{-3/4}$. With $P'=P-P_b$
the inverse of $G/\gamma+e$ on the range costs
at most $\sqrt\lambda$. Hence
$\|(P-P_b)X\psi_\sigma\|\le C/\sqrt\lambda$,
and these squared norms contribute
$O(\lambda^{-7/4})$ on averaging.
With $P'=P_b$ the extension of (115) just proved
gives $\|P_b C_f\psi_\sigma\|\le C\lambda^{-1/4}$
by (90), (117) and the incoming norm approximation.
Thus the measured occupation in this range is at most
$$
             \min\{1,C(\lambda^{-1}+\lambda^{-5/2}e^{-2})\}.
$$
Count the modes below $\lambda^{-5/4}$ and sum
dyadically above that threshold. This gives a total
mean $O(\lambda^{-5/4})$, proving the claim.

The active contribution is $O(\lambda^{-2})$ by
(83) and the active energy estimate following (84).
In the [entropy transfer](ENDPOINT.md#transfer-to-physical-entropy)
one now has local excitation weight
$O(\ell/\lambda^{5/4})$ and $\ell^2/N=o(1)$.
All other inputs stay unchanged. This proves (126).

Codex GPT-6, 2026-12-19. Analytic argument.
No independent review.
