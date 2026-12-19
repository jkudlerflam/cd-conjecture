# A quantitative second energy coefficient and sign estimate

**[Proved.]** For the physical qubit line
$XY+((2/\pi)g+h)YX+gZZ$ take $p=|g|\to0$,
$\lambda=\log(1/p)$, $\gamma=p^2\lambda$ and
$h=\tau\gamma$ with $\tau$ in a fixed compact set.
With the coefficients of [the second energy theorem](SECOND.md)
evaluated at the actual $\tau$, put
$D_\lambda=(1+\log\lambda)^2/\sqrt\lambda$. Then
$$
 e(g,h)=-s+\gamma E(\tau)
       -p^2\{C_{\rm alt}(\tau)+C_{\rm fl}(\tau)\}
                                    +O(p^2 D_\lambda).          \tag{120}
$$
For any invariant thermodynamic ground state, use
$D_*,Q_\sigma,F_\sigma,L_0$ from [(77)–(79)](SAMPLE.md)
and $d=d_*(\tau)$. Uniformly in both signs,
$$
 \begin{split}
 &\|(F_\sigma-Q_\sigma)\Omega\|+
         \|(D_*-\sigma d)Q_\sigma\Omega\|\\
 &\quad+\|(L_0-D_*/\pi)\Omega\|+
       \|(L_0-\sigma d/\pi)Q_\sigma\Omega\|
                  \le C(1+\log\lambda)\lambda^{-3/4}.           \tag{121}
 \end{split}
$$
The proof keeps the finite value of the structure
weight in the lower bound until the large logarithms
have cancelled.

## Controlling the regular part of the structure measure

Let $\nu$ be the actual bond structure measure,
$W(u)=\nu(v\le u)$, $v=|q-\pi|$,
$b=\langle B_0\rangle$, $w_*=\pi(\tau b-E(\tau))$.
Write $\nu^0$ for the free mixture (42) at $\tau$.
For $|r|\le\lambda^3$ we have
$$
     |\widehat\nu(r)-\widehat{\nu^0}(r)|+
                   |b-b_*(\tau)|\le C/\sqrt\lambda .            \tag{122}
$$
Indeed use the two measured states of (84) on
$N\sim\lambda^4$ sites, averaged over even translations.
The expectation error from the seam is
$O((1+|r|)/N)$ as in (85). Each annihilation part
of a site field relative to the corresponding
vacuum has vector norm $O(1/\sqrt\lambda)$ by the
occupation bound and two-site invariance. Wick recursion
as after (31) gives error $O(1/\sqrt\lambda)$ on
any product of at most four fields. The grid error
per vacuum contraction is $O((1+|r|)/N)$ by uniform
bounded variation of the [folded symbol](CROSSOVER.md).
Use also the outcome probabilities (77). In particular
$|w_*-d^2|\le C/\sqrt\lambda$ by (14), and $w_*$
stays bounded away from zero.

Set $\eta=\lambda^{-2}$ and let $D^\eta$ agree
with the full kernel $D_0$ in (40) outside $v\le\eta$,
extended there by the constant $D_0(\pi-\eta)$.
Then
$$
          \int D^\eta\,d\nu
          =D_0(\pi-\eta)d^2+C_{\rm fl}(\tau)+O(D_\lambda).
                                                                    \tag{123}
$$
In fact the variation of $D^\eta$ is
$O(1+\log(1/\eta))$ and that of its piecewise
derivative is $O(1/\eta)$, including jumps.
Differentiate (40) near $v=0$ using the logarithmic
singularity, and use the removable endpoint at
$v=\pi$. Its Fourier coefficients are thus bounded
for $r\ne0$ by
$C\min((1+\log\lambda)/|r|,1/(\eta r^2))$.
The zeroth coefficient is bounded by integrability.
Apply (122) to the first $\lambda^3$ terms in each
direction and sum the absolute tail $O(1/\lambda)$.
For $\nu^0$ the atom at uniform momentum gives zero,
and capping changes the connected part by $O(\eta)$
by the uniformly bounded density proved in
[the trial estimate](TRIAL.md).

## High modes with a moving cutoff

In (44)–(46) choose
$$
                  M=\exp(\sqrt\lambda),\qquad m=Mp .
$$
All ring limits are still taken first at fixed $p$.
The normal costs in (44) are unchanged by this choice,
with loss $O(p^2/\sqrt M)$ by (33), and the commutator
cost there is $O(p^3(1+\lambda))$. Define
$$
           I=\int_m^\eta(w_*-W(u))_+\,\frac{du}u .
$$
The high part satisfies
$$
  \int D_>(q)\,d\nu\le
        \frac{w_*}\pi(\lambda+\log(2/M)-1)
                       +C_{\rm fl}(\tau)-I/\pi+O(D_\lambda).    \tag{124}
$$
Use continuum kernels, with the uniform Riemann
sum convergence of (45) at each fixed $p$. Here
are the errors when both cutoffs move.

* Restoring the high denominators costs $O(M^{-1/2})$
  as in (45). For $v\ge\eta$, omission of low terms
  and changes to mixed denominators cost $O(m/\eta)$
  by the $4/r$ bound on the interval of length $2m$.
* For $v\le\eta$ use the comparison
  $Q(v)=c_\eta+\pi^{-1}\log(\eta/\max(v,m))$,
  $c_\eta=(\log(2/\eta)-1)/\pi$.
  On $v\le p\sqrt M$ the difference is
  $O(M^{-1/2}+m^2(1+\lambda))$ by the starting point
  $2m+v$ and the mixed interval of length at most
  $2v$ in (45). This includes the error of the
  zero-displacement integral by expansion of
  $\log\cot(m/2)-\cos m$. Elsewhere up to $\eta$ an
  upper error $O(1)$ suffices, since the mass there
  is $O(\eta^{4/9}+1/\log M)$ by (18), (37).
* Relative to the capped kernel the constant correction
  is $(c_\eta-D_0(\pi-\eta))W(\eta)$, and the integral
  term is $\pi^{-1}\int_m^\eta W(u)\,du/u$.
  Bound this last term by
  $(w_*\log(\eta/m)-I+C\eta^{4/9})/\pi$ using (18).
  Now $W(\eta)=w_*+O(\eta^{4/9}+1/\lambda)$, and in
  (123) replacing $d^2$ by $w_*$ costs
  $O((1+\log\lambda)/\sqrt\lambda)$ by (122).

Combining constants gives (124). In particular no
rate of convergence for a limiting scaled detuning
is needed.

## Low square and cancellation

Use (46) with $\rho=\sqrt{w_*}$ at the current $p$.
The proof by the positive square works for any
positive $\rho$ once the upper estimate on the
opposite-endpoint weight is available. Here
$W(2m)\le\rho^2+C m^{4/9}$ by (18). We get
$$
 \langle H_{\rm lo}\rangle/(p^2 L)
      \ge -\frac2\pi\int_0^M(\sqrt{x^2+\rho^2}-x)\,dx
                                            -O(D_\lambda)
$$
in the large-ring limit. For clarity, all cutoff
errors in that square are smaller than any inverse
power of $\lambda$:

* The constant and linear trace remainders of size
  $O(p m^2 L)$ before division cost $O(p M^2)$.
  The entries of $P K^{-1}P$ are bounded by
  $C(1+\log M)$ by integration with the positive
  lower bound on $\rho$. Thus the antisymmetric
  correction costs $O(m(1+\log M))$ after division.
* In the remaining quadratic trace the inner sum
  is at most $4\rho^2\cos^2 k+C(m^{4/9}+m^2)$.
  Its error is multiplied by at most $C(1+\log M)$
  after the momentum sum. In the final kinetic
  integral one may replace $\sin k$ by $k$ and
  $\cos k$ by one at either endpoint in the scaled
  variables, using the Lipschitz norm of the
  two-component Euclidean length. The error is at
  most $C p^2(M^4+M^3)$.

Combine this bound with (124) in (44). The leading
logarithm combines with $h b$ to give $\gamma E(\tau)$.
The cutoff-dependent terms give
$$
 \frac2\pi\int_0^M(\sqrt{x^2+\rho^2}-x)\,dx+
       \frac{\rho^2}\pi(\log(2/M)-1)
 =\frac{\rho^2}\pi(\log(4/\rho)-1/2)+O(M^{-2}).
$$
Only now replace $\rho$ by $d$ using (122), at cost
$O(1/\sqrt\lambda)$. We have proved the lower half
of (120) with the extra positive term $p^2 I/\pi$.
Compare with (119) to obtain (120) and
$$
                             I=O(D_\lambda).                    \tag{125}
$$

## Signs and the part below the cutoff

For every fixed $0<\alpha<1$ and $v\ge p^\alpha$,
(125) and monotonicity give
$W(v)\ge w_*-C_\alpha D_\lambda/\lambda$ by
integrating to $\min(v,\eta)$. Thus in (105) one
can replace $o(1/\lambda)$ by $O_\alpha(D_\lambda/\lambda)$.
This proves the first line of (121) and the corresponding
error on the outcome probabilities.

To estimate $L_0$ use the [indicator argument of (106)](DEFICIT.md).
Use inner radius $\lambda^{-16}$ and outer radius
$\lambda^{-4}$ for the distant block. Both masses
are $w_*+O(D_\lambda/\lambda)$ by (18) and (125).
The inner and outer multiplier errors for a block
of order $\lambda^{12}$ are respectively
$O(\lambda^{-4})$ and $O(\lambda^{-8})$ there.
Thus the squared error of replacing its multiplier
by the inner indicator is $O(D_\lambda/\lambda)$.
Write $I_u={\bf1}_{v\le u}$. In the logarithmically
averaged indicator, the part from $\lambda^{-4}$ to
one again costs $O(\log\lambda/\lambda)$ in norm.
On $[m,\lambda^{-4}]$ Jensen, (125) and (18) give
squared error $O(D_\lambda/\lambda)$ relative to
the constant inner indicator in the integrand.

On the remaining interval use the triangle inequality
**before** integrating. Equations (18), (37) bound
the additional norm by
$$
 \begin{aligned}
 \frac1\lambda\int_p^m \|I_u-I_{\lambda^{-16}}\|_{L^2(\nu)}
                                                  \,\frac{du}u
 &\le \frac C\lambda\int_0^{\sqrt\lambda}
        \left((1+x)^{-1/2}+\sqrt{D_\lambda/\lambda}
                                   +m^{2/9}\right)dx\\
 &\le C\lambda^{-3/4}.
 \end{aligned}
$$
Here $x=\log(u/p)$ and the trivial mass bound covers
$x<1$. The uniform multiplier error $O(1/\lambda)$
of (78) and the same commutator argument as in (106)
complete (121).

Codex GPT-6, 2026-12-19. Analytic proof.
No independent review.
