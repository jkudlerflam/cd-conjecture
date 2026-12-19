# A uniform pressure comparison with power savings

**[Proved.]** Use the scales of [the physical angular law](ANGULAR_SPIN.md)
with $|k|\le C\lambda$ and bounded $\beta,w,t$. Keep
$e^2=\lambda^3/B$, $B=\log(1/\lambda)$. Let $K_0$ be
the actual tilted number-conserving gas in that proof.
For bounded real $b'$ take
$$
         K_U=K_0+e A_{U;k},\qquad U=b'F_0,
$$
where $F_0$ is the critical column. Write $W_j,\Pi_j$
for pressure functionals per site and equilibrium
pressures. There exists $\alpha>0$ independent of
these controls for which
$$
        \Pi_U=\Pi_0+e^2\chi_0(U)+O(e^2\lambda^\alpha).
                                                                    \tag{34}
$$
Moreover, the rotation in (31) can be chosen with
growing finite range so **every** optimizer of $K_U$
becomes a near optimizer of $K_0$ within the same
power error. An initial pressure error up to $O(e^2)$
is just added to this bound. The rotation changes the
marginal on any $O(1/\lambda)$ sites by $O(\lambda^\alpha)$
in trace norm. The comparison is to the actual
number-conserving pressure, with no assumed rate of
convergence to its cubic limit.

## Testing a growing collection of quartets

We give the details needed to strengthen [the trace bound](FOUR_TRACE.md).
Use means $m,\rho$ as in (26), and put $a(y)$ equal
to the averaged annihilation amplitude of (12) with
phase $e^{4ikx}$ **without** the factor $1/e$, at
relative tuple $y=(i,j,l)$. Use bulk means, allowing
a seam which is removed before scaling. For $R\ge4$
write $P(R)$ for polynomials with fixed nonnegative
coefficients, increasing as needed but independent of
all small parameters. Let $\psi_R$ cut off in sup radius
at $8R$, equal to one through $4R$, with Lipschitz
constant $C/R$. Then
$$
 \|\psi_R a\|_0\le C\sqrt m\left(\sqrt{\log R}+
                   P(R)(\sqrt\rho+|k|+e^{-cR})\right).
                                                                    \tag{35}
$$
Use $a$ only on the allowed octant and the critical
energy norm, irrespective of the small actual angle.

Here is a quantitative verification. The bound for
one tuple of span $S$ is $C(1+S)^2\sqrt m$ by (28)
of [the triple proof](SOURCE.md), valid with the
real $\mathcal M_c$. In the cube through $10R$ require
a clean collar of length $R$ on either side, with
all input sites in the enlarged interval empty as in
the trace proof. Each omitted matrix element costs
$P(R)\sqrt{\rho m}$ after translation averaging, by
Cauchy-Schwarz with the one- and three-particle
probabilities. One may use a common interval for
both ends of an edge; the same bound pays for any
such replacement. All these losses are polynomial
since there are $O(R^3)$ tuples, the intervals have
length $O(R)$, and the probability estimates (4)
are polynomial. No sum over individual exterior
words is required.

Divide by the touching profiles of (W), including
the third gap for each tuple. For each legal unit
particle step apply the common-input Cauchy-Schwarz
argument of (12). Its squared difference is bounded
by a constant times the corresponding translated
squared output differences, divided by $L$ and
summed over exteriors, plus
$P(R)m(\rho+k^2+e^{-2cR})$. The extra $|k|$ in
amplitude accounts both for moving the starting
site in the phase and replacing the profiles by their
critical values. The latter change is uniformly
$O(|k|)$ by the geometric formula for the profiles.
The possible extra exterior profile on a moving
outer particle differs from one by $O(e^{-cR})$ by
the collar. In summing the main costs each tagged
edge occurs for at most four consecutive quartets.
Thus (18) controls their sum by $Cm$. Axis gradients
of $a/W$ use at most two such moves with bounded
multiplicity. This proves the gradient estimate before
the cutoff with the stated polynomial errors.

Similarly for $4\le T\le 20R$ the sum of $|a|^2$ in
the cube at $\min(i+j,j+l)\le T$ is at most
$$
          C T^2\log(e_{\rm nat}T)m+P(R)\rho m.
$$
Indeed on clean outputs each close consecutive triple
can have only one next particle per side, so use (15)
of [the exclusion proof](EXCLUSION.md). This pays
for the two exponential costs of (13) by summation
in $T$. At $T=20R$ it pays for the gradient of the
cutoff at cost $O(m\log R)$ plus polynomial errors.
This proves (35) without a limiting compactness
argument.

## Finite rotations on either variational test

Let $h=h_R$ be given by (32) for $U$, uniformly for
bounded $b'$ by linearity. Then
$$
    \left|\langle A_{U-G_0h;k}\rangle/L\right|
    \le C\sqrt m\left(
           R^{-\delta}\sqrt{\log R}+
               P(R)(\sqrt\rho+|k|+e^{-cR})\right).               \tag{36}
$$
Indeed insert $\psi_R$ against $a$, losing only the
exponential tail of $U$ by the one-tuple estimate.
The remaining pairing is in the energy dual, so apply
(32),(35). The support of $G_0 h$ is still in the
region where the cutoff equals one.

Put $D=\exp(eS_{h;k})$. All fixed nested commutators
through degree three with $K_0$ or $A_{U;k}$ have
norm at most $LP(R)$ by counting overlaps and using
the uniform pointwise bound on $h$. For a state obeying
(30), Taylor expansion as in (31) but **before** using
stationarity gives
$$
 W_0(D\Gamma D^\dagger)=W_U(\Gamma)
   + e\langle A_{U-G_0h;k}\rangle/L-e^2\|h\|_0^2+
                     O\left(e^2 P(R)\sqrt\lambda\right).         \tag{37}
$$
In the linear commutator the change of the fibre from
$G_0$ costs $P(R)\lambda\sqrt m$ before multiplying by
$e$, by the tuple bound and $|H-(u_c-4)|+|k|+|\zeta|=O(\lambda)$. All occupied-input remainders there
cost $P(R)\sqrt{\rho m}$. The double commutator per
site differs from its critical empty diagonal by
$P(R)O(\sqrt\rho+\lambda)$, using the vacuum probability
on each support. Taylor remainders are $O(e^3 P(R))$
by unitarity.

For a state $\Gamma'$ obeying (30), expanding in the
reverse direction gives
$$
 W_U(D^\dagger\Gamma'D)=W_0(\Gamma')
     - e\langle A_{U-G_0h;k}\rangle_{\Gamma'}/L
     +e^2(2\operatorname{Re}\langle h,U\rangle-\|h\|_0^2)
     +O(e^2 P(R)\sqrt\lambda).
$$
Here the additional commutator of the source has
empty entry $2\operatorname{Re}\langle h,U\rangle$.
Thus no smallness of the energy of the transformed
state has to be assumed.

Choose $R=\lceil\lambda^{-\nu}\rceil$ with $\nu>0$
small enough that every $P(R)\sqrt\lambda$ above
is $O(\lambda^{1/4})$. The errors in (36) times $e$
are $O(e^2\lambda^\alpha)$ for some $\alpha>0$,
and the scalar replacements by $\chi_0(U)$ have
the same accuracy by (32). Apply the two comparisons
to the respective optimizers, which satisfy (30)
even with $O(e^2)$ initial pressure error. This proves
(34) and the near-optimizer claim. On an interval of
$J$ sites the trace norm cost of $D$ is bounded by
$e(J+1)P(R)$ as in [the interval proof](DRESS_STATES.md).
Decrease $\nu$ and $\alpha$ as necessary to obtain
the stated power there as well.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
