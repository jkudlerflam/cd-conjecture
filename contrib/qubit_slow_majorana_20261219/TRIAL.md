# A quantitative trial for the second qubit energy coefficient

**[Proved.]** In the [second coefficient formula](SECOND.md)
take $p=|g|\to0$, $\lambda=\log(1/p)$, $\gamma=p^2\lambda$
and $h=\tau\gamma$ with $\tau$ in a fixed compact interval.
For the unrestricted thermodynamic minimum,
$$
 e(g,h)\le -s+\gamma E(\tau)
    -p^2\{C_{\rm alt}(\tau)+C_{\rm fl}(\tau)\}+O(p^2/\lambda).
                                                                    \tag{119}
$$
In fact the final inverse logarithm can be replaced
by any fixed inverse power. The comparison uses the
coefficients at the actual detuning. We give the
estimates needed when the rotation range in (47)
grows with $\lambda$.

## Product trial

Write $b=b_*(\tau)$, $d=d_*(\tau)$ as in (14). They
are bounded with $d$ bounded below. The product trial
preceding (47) has density
$$
 -F(1+g b,g d)+(s g+h)b
     =-s+\gamma E(\tau)-p^2 C_{\rm alt}(\tau)+O(p^3\lambda).
$$
For precision, at $0<x<1/2$ the derivative
$F_z(1,x)/(sx)$ is the integral following (19)
with $v=x$. Replacing $1-x^2$ in the denominator
by one costs $O(x^2\log(1/x))$. For the numerator
one this gives $\operatorname{arsinh}(1/x)$. For
the remaining numerator $\sqrt{1-t^2}-1=O(t^2)$
replace the denominator by $t$ with the same error,
splitting at $t=x$. The constant integral is
$\log2-1$ by $t=\sin k$. Integrate the resulting
$\log(4/x)-1+O(x^2\log(1/x))$ derivative ratio
and use homogeneity. This proves the stated remainder.

## Local norms of the rotation

Use exactly the finite-ring trial, $H_a,R,S,P_n$
of [the matching rotation](SECOND.md#matching-trial-by-finite-range-rotations).
Take the large-ring limit at each $p,n$ first.
Here $n$ will be a power of $\lambda$. We show that
the errors there denoted by constants depending on
$n$ grow at most polynomially where needed.

On the vector space of bilinears $i y_j y_k$,
$j<k$, use Euclidean coefficient norm. The map
$\mathcal B=\operatorname{ad}_{H_a}$ is self-adjoint
in this norm by orthogonality in normalized trace.
It acts on two Majorana indices by the sum of the
one-index actions, each of norm at most $4(1+p)$
by row sums. Hence $\|\mathcal B\|\le 8(1+p)$ and
$\|\mathcal B-\mathcal B_0\|\le8p$ for the uniform
active chain. In particular $I-\mathcal B^2/64$
is a contraction for small $p$. The identity
$$
 P_n(\mathcal B)=\frac{\mathcal B}{64}
         \sum_{j=0}^{n-1}(I-\mathcal B^2/64)^j
$$
gives norm $O(n)$ and difference $O(p n^2)$ from
$P_n(\mathcal B_0)$ by telescoping. Applying to
one bond yields a bilinear supported within distance
$2n$ by the nearest-neighbour commutators. There are
$O(n^2)$ possible entries there. Thus its operator
norm is $O(n^2)$ by the absolute coefficient sum
and the operator difference is $O(p n^3)$.

Consequently $S$ is a sum of one even term per site
of norm $O(n^2)$ and range $O(n)$. Every fixed-order
nested commutator used in (47), including the integral
Taylor remainder through third order, has norm per
site at most a fixed polynomial in $n$. At each step
there are $O(n)$ starting positions intersecting the
already formed support, and conjugation in the remainder
preserves the norm. The finite-ring centring errors
still tend to zero at each $p,n$. The first commutator
expectations which vanished in (47) still vanish.
Thus after dividing the density correction by $p^2$,
all Taylor and omitted purely slow terms together
cost $O(p\,\mathrm{poly}(n))$.

In the coefficient (47) replace the active commutator
and the bilinears by their uniform versions using the
same polynomial bounds. One may also replace the active
vacuum in that coefficient at cost
$O(p\lambda\,\mathrm{poly}(n))$. Indeed the alternating
active Fourier projector differs from the uniform one
by at most $C\min(1,p/|\sin k|)$ from the two-site
symbol in (11), so every covariance entry differs
by $O(p\lambda)$ in the thermodynamic limit. Each
commutator density expands into polynomially many
bounded-degree monomials with polynomially bounded
coefficients. Use Wick expansion on the active factor,
keeping the slow state at the actual $\tau$.

## Missing fluctuation weight

The resulting negative correction is (47) on the
uniform active vacuum. Its magnitude differs from
$C_{\rm fl}(\tau)$ by at most $C/\sqrt n$. Indeed
the connected slow measure has uniformly bounded
density. The projector symbols have uniformly bounded
variation by the [two-component symbol estimates](CROSSOVER.md),
so the two cross contractions in (42) have product
$O((1+|r|)^{-2})$ uniformly. Integrate the missing
weight in the pair formula (5) over both pair
momenta. Up to a constant this is bounded by
$$
 \int_0^\pi\int_0^\pi
     \frac{\exp[-c n(\sin k+\sin l)^2]}{\sin k+\sin l}
                                                   \,dk\,dl
                  \le C/\sqrt n .
$$
In fact the discarded multiplier is
$(1-u^2/64)^{2n}$ at $u=4(\sin k+\sin l)$.
Fold both momenta at $\pi/2$ and integrate in their
sum. The integrable corner singularities cause no
loss since each sum has a section of length at most
that sum. This also justifies the continuum integral
by starting with the full kernel against (42) and
subtracting the continuous regularized kernel.

Take $n=\lceil\lambda^2\rceil$ to obtain (119), or
a higher power for any fixed inverse logarithmic
accuracy. No uniformity in the desired power is used.

Codex GPT-6, 2026-12-19. Analytic argument.
No independent review.
