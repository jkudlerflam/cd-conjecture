# The logarithmic response tensor of an interacting spin chain

**[Proved.]** Let $X$ satisfy the [free hypotheses](README.md).
Consider any fixed finite list of bounded finite-range
translation sums $V_b$ on the spins. Assume either that
all are parity even or that $d_*>16$, where $d_*$ counts
all transverse zeros with multiplicity. Write
$$
 K(r)=X+\sum_b r_b V_b,\qquad p=|r|.
$$
For each even part let $a_b$ denote its expectation per
cell in the infinite $X$ sea and $m_b(k)$ the excitation
symbol of its Wick quadratic part. At each distinct zero
momentum $q$ use an orthonormal basis of crossing vectors
diagonalizing the velocity on the kernel of $h(q)$.
For $m_r=\sum r_b m_b$ define a real symmetric matrix $G$
by its quadratic form
$$
 r^\top G r =
 {1\over 2\pi}
 \sum_q\ \sum_{i:v_i<0,\ j:v_j>0}
          {|\langle i,m_r(q)j\rangle|^2\over |v_i|+|v_j|}.
                                                               \tag{7}
$$
The inner sum is over the kernel at this same momentum.
The outer sum includes both $q$ and $-q$ if different.
The form is positive semidefinite, independent of bases
within repeated velocities.

For the thermodynamic ground energy per cell,
$$
 e(r)=e(0)+a\cdot r-r^\top G r\log(1/p)+O(p^2).
                                                               \tag{8}
$$
The same estimate holds for ring ground densities and
free energies with an additional $O(J^{-2}+T^2)$
error. In particular a bounded Hermitian remainder of
norm $O(Jp^2)$ is harmless for these statements.

For the unmodified linear family, any state with energy
per cell within $O(p^2)$ of the minimum, on rings with
$J^{-1}=O(p)$ or in thermodynamic limits, satisfies
$$
 \frac{\langle V_b\rangle}{J}
   = a_b-2 (G r)_b\log(1/p)+O(p\sqrt{\log(1/p)}) .
                                                               \tag{9}
$$
In a direction $b$ with $G_{bb}=0$ the error is $O(p)$.
These estimates allow both one-sided slopes of the
thermodynamic energy. There is a leading logarithm
exactly in directions coupling opposite velocities at
a common zero. Thus at a symbol with only definite
crossings every allowed perturbation has ground energy
equal to its affine approximation within $O(p^2)$.

## Proof

By the [energy comparison](LIMITS.md#comparing-energies)
and [its general version](ARBITRARY.md), replace $K$ by
the affine plus Wick quadratic chain $Y$ with density
error $O(p^2+J^{-2})$. At nonzero temperature add the
[finite-ring drop bound](LIMITS.md#thermal-limit).
All constants are uniform on the unit sphere of the
fixed list by the same coefficient estimates. For $Y$
the derivative at zero is the sea expectation $a$ by
Wick ordering or differentiation under the integral,
since the exceptional momenta have measure zero.

The nonlinear part is that of
$$
       {1\over4\pi}\int \operatorname{tr}\min(h(k)+m_r(k),0)\,dk .
$$
Within distance $C p$ of any zero its departure from
the affine integrand is $O(p)$ by the norm bound.
Elsewhere at distance $\rho$ from the nearest zero
the second-order term of the trace is
$$
       -\sum_{\lambda_i<0<\lambda_j}
         {|\langle i,m_r(k)j\rangle|^2\over\lambda_j-\lambda_i},
$$
with error $O(p^3/\rho^2)$. For instance differentiate
the negative spectral projection along the perturbation.
Its first derivative has only opposite-sign entries,
given by the divided difference of the sign test.
Its second derivative costs $O(p^2/\rho^2)$ by the
vertical resolvent integral, bounding the three resolvents
by $C/(\rho+|y|)$ at height $y$. Multiply by $m_r$ for
the derivative of the trace and integrate in the
perturbation parameter. This uses only the sign gap.

The integrated remainder is $O(p^2)$. On each side of
$q$ only pairs in (7) produce a pole. Replacing each
numerator by its value at $q$ and its denominator by
$(|v_i|+|v_j|)\rho$ costs $O(p^2)$ in the integrand
by smoothness. The pair reverses roles on the other
side, yielding (7)–(8) with the displayed factor two.
For (9) use the trial energy of the given state at
$r\pm p(\log(1/p))^{-1/2} e_b$. The two divided
differences in (8) give the bound, including the
allowed excess. If $G_{bb}=0$ its entire row vanishes,
so use steps $p/2$ instead.

## A qubit example with a genuine quartic perturbation

Take the one-site invariant nearest-neighbour family
$$
        -\sum_j(X_j X_{j+1}+(1+h) Z_j)+g\sum_j Z_j Z_{j+1}.
$$
It has product Z parity. Write $p=\sqrt{h^2+g^2}$.
Then
$$
 e(h,g)=-{4\over\pi}-{2h\over\pi}+{16g\over3\pi^2}
 -{1\over2\pi}\left(h-{16g\over3\pi}\right)^2\log(1/p)+O(p^2).
                                                               \tag{10}
$$
Indeed with Majoranas $a_j,b_j$ obtained by prefixing
$X_j,Y_j$ by the Z string, put $O_l=i a_{j+l}b_j$.
The unperturbed density is $O_0-O_1$ and $-Z_j=O_0$.
The off-diagonal polynomial is $1-e^{ik}$ with
excitation energies $\pm2|1-e^{ik}|$ and velocities
$\pm2$ at zero in the smooth frame. Differentiating
the negative energy integral in coefficient $l$ gives
$$
 g_l=\langle O_l\rangle=
 \int_0^{2\pi}\sin((l-1/2)k)\,{dk\over2\pi}
             ={1\over\pi(l-1/2)} .
$$
Different sites of the same Majorana species have zero
contraction by the off-diagonal symbol. The ZZ density
has scalar $g_0^2-g_1g_{-1}$ and quadratic contribution,
with constants omitted after summing over translations,
$2g_0 O_0-g_{-1}O_1-g_1 O_{-1}$. Thus the polynomial
change at zero is $h-16g/(3\pi)$, real and perpendicular
to the imaginary derivative of the old polynomial.
The opposite-velocity matrix element has twice this
modulus. Formula (7) gives (10). The vanishing logarithm
on one line specifies a first-order mass cancellation.
The critical point at nonzero $g$ is not determined by
this calculation.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
## Five-state consequence

Use the [physical perturbation comparison](../d5_recorded_20261219/ROBUST.md)
or [its alternating version](../d5_recorded_20261219/ALTERNATING_LIMITS.md).
For fixed even $n\ge10$ all the crossings of the ideal spin
symbol are definite by the arc argument, including at
coincidences. Hence $G=0$ for arbitrary bounded physical
bond directions compressed to the spin chain. Keep all
spin parameters fixed. If $f_{\rm ph}(r)$ denotes the
unrestricted physical ground energy per $n+6$ sites with
the added $\delta_s r\sum V_j$, then
$$
 {f_{\rm ph}(r)-f_{\rm ph}(0)\over\delta_s}
  = r\,a_{\rm sp}+O_{n,t}(\xi/t^4+\kappa^2+r^2),
$$
where $a_{\rm sp}$ is the sea expectation of the compressed
bond sum per cell. Indeed apply (8) on the finite-dimensional
space of the compressed bonds and the possible finite-record
interaction, then subtract the result at zero added bond.
The record term is identical in both comparisons. The
physical norm errors are within the displayed bound.
In particular if $\sqrt{\xi/t^4}+\kappa=O(|r|)$, both
one-sided physical slopes in these units are
$a_{\rm sp}+O_{n,t}(|r|)$ by secants at fixed upper controls.
This does not imply analyticity at fixed microscopic
couplings.
As a normalization check one can replace the last integral
for $g_l$ by its 8192-point midpoint sum with
$k=2\pi(j+1/2)/8192$. For $l=-1,0,1$ it gives
$(-0.21220660,-0.63661978,0.63661978)$ and
$2g_0-g_{-1}-g_1=-1.69765273$ in under a second with NumPy.
