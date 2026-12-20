# Qubit interval entropy including the quantum fluctuations

**[Proved.]** Under [the number-averaged interval hypotheses](FLUCT_STATE.md)
let $\bar\rho_I$ be the interval state averaged over number
phase. With $a,V,\sigma,\omega$ there and natural logarithms,
$$
 \boxed{\displaystyle
 \mathcal S(\bar\rho_I)=H_2(a)+(1-a)\mathcal S(\omega)
       +a\left[\tfrac12\log(2\pi e_{\rm nat} Z V)
                      +\mathcal S(\sigma)\right]+o(1).}          \tag{FE1}
$$
Drop absent components. The constant $\mathcal S(\sigma)$
uses the **conditional** covariance (FQ1). The vacuum entropy
is $\operatorname{Tr}g(C_l)$ with
$g(x)=(1+x)\log(1+x)-x\log x$ and $g(0)=0$, since in
eigenmodes $\omega$ is a product of geometric states.
These entropies are finite and continuous in the stated
parameter ranges for each fixed $l$. The term in $\log Z$
comes from the occupied count. It is not an identification
of microscopic Virasoro charge.

For physical equilibrium at
$t\ge\lambda^\eta$ for sufficiently small fixed $\eta>0$,
the **actual** state has trace distance $o(1)$ from
$\bar\rho_I$ and the same entropy to $o(1)$. In strict
vacuum this conclusion holds also with no temperature
restriction.

## Entropy bounds uniform in the count register

For a positive substate $A$ write $s(A)=(\operatorname{Tr}A)
\mathcal S(A/\operatorname{Tr}A)$, zero at mass zero.
Let $A_j$ be local excitation blocks after deletion of
the constant. We need to control $\sum_j s(A_j)$, with
no dimension factor from the number of counts. We give
the details for any subset of the blocks.

Use the Haar basis with integer splits in
[the local mode proof](FLUCT_WEYL.md#a-single-number-conserving-test-with-two-descriptions).
The sum of the single-mode count entropies beyond resolution
$M$ is at most $C_l M^{-1/4}$ in the limsup. This applies
also to physical qubits by [the weighted comparison](WEIGHTED.md#a-basis-from-interval-halves).
At internal nodes its trace errors are smaller than any
power of $1/Z$, and there are only $O_l(Z)$ such nodes.
At leaves use the direct physical estimates. The full
orthogonal square-root moment is bounded. Indeed transferring
from the gas costs at most the square root of the product
of the count-law mass error and the sum of the means,
the latter $O_l(Z)$. All these estimates survive deletion
of the constant, which preserves occupation laws.
For blocks retained in a subensemble, the same bounds
hold in weighted sum by nonnegativity and concavity of
the count entropies. Thus discarding the tail modes costs
at most $C_l M^{-1/4}$ in the weighted conditional entropy
by subadditivity and the entropy triangle inequality.

In the fixed remaining modes pinch at total occupation $K$.
If the summed high probability is $v$, this costs at most
$H_2(v)$ by concavity including omitted mass as low, or
equivalently by conditioning a binary flag. Discarding
the high part also removes at most $H_2(v)$ in the mixing
terms. Its weighted conditional entropy is at most
$$
       C_l b+v\log\operatorname{Tr}e^{-b\sqrt N},
             \qquad v\le C_l/\sqrt K ,
$$
where $N$ counts the retained modes and $b>0$. This is
the [finite-mode Gibbs estimate](FLUCT_MODES.md#compactness-and-entropy).
Send $K$ to infinity at fixed $M$ and then $b$ to zero.
The argument shows that sums of $s$ can be computed to
arbitrary accuracy by tracing the high modes and projecting
in finitely many modes. It also applies to the full
**vacuum** submixture, keeping the extra constant mode
there. Its first moment is bounded by (FL3) on the
low label and the classifier error times its $O(Z)$
count cutoff near coexistence. In strict vacuum sum the
cell means as in (FL3). For the physical vacuum submixture
a square-root moment suffices and follows from the same
trace comparison by Cauchy-Schwarz with the full means.

The corresponding entropy estimates hold for $\sigma_x$
integrated against the normal density. In addition to
[the centred bounds](FLUCT_STATE.md#construction-and-regularity-of-the-gaussian-family),
the displacement occupation in a real Haar mode $v$ of
interval size $s$ is $x^2|\langle d,v\rangle|^2/(4V^2)$.
Here $|\langle d,v\rangle|\le C_l s^{3/2}$. Indeed subtract
one from the first spectral multiplier since $\int v=0$.
The remainder is bounded by $C/(1+q^2)$ and
$|\widehat{1_I}(q)|\le C_l/(1+q)$,
$|\widehat v(q)|\le C s^{3/2}q$. This proves the estimate
by integration. For $\omega$ the same Haar occupation
bound follows from $\int q^2 c(q)dq<\infty$ uniformly,
and the constant occupation is bounded by its total mean.
Thus its entropy is finite and continuous by finite-mode
approximation and trace continuity. These bounds also
follow along convergent parameter subsequences.

## Combining the limits

For the occupied part compute $\sum_{j\in D}s(T_j)$ as
the integral of $s$ of the operator histogram with heights
$\sqrt Z\,1_D(j)T_j$ and mesh $1/\sqrt Z$, using homogeneity.
After the finite-mode truncations its limit is the integral
for the corresponding truncated $a\varphi_V(x)\sigma_x$
by (FQ2). Indeed on compact intervals use uniform convergence
and continuity of $s$ in fixed dimension. Tails are bounded
by their mass times the log dimension. The fixed-resolution
lattice Haar modes converge to their continuum versions,
so the finite-mode identifications may be made by one-particle
unitaries tending strongly to the identity with their inverses.
Their second quantizations converge strongly by testing
finite-particle vectors. Removing the truncations as above,
and using the displacement invariance of entropy, gives
$$
                \sum_{j\in D}s(T_j)=a\mathcal S(\sigma)+o(1).
$$
The same argument on the whole vacuum substate without
a register gives
$s(\sum_{j\notin D}\rho_j)=(1-a)\mathcal S(\omega)+o(1)$.

The entropy of the register distinguishing each occupied
count and a single vacuum symbol is
$H_2(a)+(a/2)\log(2\pi e_{\rm nat} Z V)+o(1)$.
Indeed use the occupied portion of
[the count proof](FLUCT_LATTICE.md#entropy-without-a-rate-of-convergence)
with the parent label, changing to the local one at
variation cost $O(1/Z)$ with $O(Z)$ means. Common mass
and the geometric bound make the entropy error $o(1)$.
The physical comparison costs still less. Since all these
components are orthogonal, the entropy chain rule proves
(FE1).

## Temperature and vacuum

Under the stated thermal condition the
[twist comparison](THERMAL_PHASE.md#enough-precision-on-the-microscopic-chain)
applies on the whole interval. Its length is smaller
than one third of the twist length there. The rotation
trace error is a positive power of $\lambda$ uniformly
in angle. To bound the entropy gain, for **any** state
of mean count $O(Z)$, pinch into the two sectors below
and above $K=\lceil Z^3\rceil$. The pinching cost is
$o(1)$ by the binary entropy bound. The high sector of
weight $v=O(Z^{-2})$ can gain at most $v g(CZ/v)=o(1)$
by dephasing, since its count can be copied isometrically
to a register. On the low sector the dephasing equals
averaging $K+1$ equally spaced rotations. Each rotated
normalized substate is at trace distance at most a
power of $\lambda$ from the unrotated one by projection.
The information gained by retaining the angle label
is $o(1)$. To see this, compare the labelled state with
the product of uniform label and unrotated substate.
At trace distance $b$ their conditional label entropies
differ by at most
$$
     b\log(K+1)+(1+b)H_2(b/(1+b)).
$$
Add the opposite positive parts of their difference to
make a common normalized mixture. The conditional entropy
of the classical label lies between zero and $\log(K+1)$
and mixing costs between zero and the mixing entropy by
adjoining the flag. This proves the bound. It avoids
a dimension factor from all the site modes.

In strict vacuum, on any subsequence with $t\to0$ the
right side of (FE1) tends to zero and the averaged state
tends to vacuum. Projection onto vacuum has the same
probability before averaging. Positivity gives the trace
conclusion and averaging increases entropy. Subsequences
with positive limiting $t$ are thermal. This completes
the claims.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
