# A distant phase reference for the whole qubit count register

**[Proved.]** Use the unaveraged rotated gas of
[the phase estimate](FLUCT_ANGLE.md) under the occupied
pressure hypotheses with $t\to0$. Work along any subsequence
with positive limiting occupied weight. No lower bound on
tilt is required except where explicitly stated. Write
$Y$ for the total count on a fixed interval of scaled
length $l>0$, and $D$ for its occupied label. Identify
the whole local Fock space by the isometry
$$
 |j-r\rangle_{\rm const}\otimes v_r\longmapsto
                    |j\rangle_{\rm reg}\otimes v_r ,            \tag{FR1}
$$
with $v_r$ an $r$-particle excitation. This keeps coherence
between total counts. Use an identical fixed smooth mode
as in (FA1) translated outside the sample at scaled
distance tending to infinity sufficiently slowly.

The conditional state on $D$ can be approximated within
$O_R(Z^{-1/2})$ in trace norm, with $R$ the slowly increasing
scaled parent size, by a normalized state on the right
of (FR1) with the following representation. It is obtained
by averaging over an angle $\theta$ with probability density
$\mu(\theta)$ relative to normalized circle measure $du$,
using vector amplitudes $\psi_j(\theta)$ on the excitation
and auxiliary factors. More precisely, let
$$
 M_j(\theta)=\operatorname{Tr}_{\rm aux}
              |\psi_j(\theta)\rangle\langle\psi_j(\theta)|,\qquad
 M_j=\int M_j(\theta)\,du,\qquad
 \mu=\sum_j\operatorname{Tr}M_j(\theta).
$$
The approximant is the integral of the reduced outer
products of $\sum_j|j\rangle\psi_j(\theta)$ with respect
to $du$. Thus the weights are included in the vectors.
The following estimates hold:
$$
 \begin{aligned}
 \int\sum_{j\in\mathbb Z}
       \|\psi_{j+1}(\theta)-e^{i\theta}\psi_j(\theta)\|^2\,du
                                                 &\le C_R/Z,\\
 \int\sum_j\|M_j(\theta)-\mu(\theta)M_j\|_1\,du     &=o(1),\\
 I(Y:\theta)&=o(1).
 \end{aligned}                                                     \tag{FR2}
$$
The last line is classical mutual information for the
density $\operatorname{Tr}M_j(\theta)$. In the first line
one may impose $C_R$ growing more slowly than any prescribed
diverging bound, by increasing $R$ slowly enough.
If $\epsilon_0\to0$ in (FA1), then $\int|\mu-1|du=o(1)$.
If also $\epsilon_0^2\log Z\to0$ then $\int\mu\log\mu\,du=o(1)$.

## Producing a slowly varying vector

Take a parent enclosing both intervals as in (FL3),
at first with fixed large scaled size comparable to $R$.
Project a purification onto its occupied event $D'$,
**without** dephasing its count, and normalize. After
reducing to the sample this is the claimed approximant.
Indeed the $D'$ and $D$ projections commute and their
mismatch probability is $O_R(1/Z)$ by (FL3). The
difference of projected vectors has squared norm
exactly that probability. The weight is bounded below
on this subsequence. Take $R$ to infinity sufficiently
slowly in all such estimates.

Measure the exterior smooth mode $b_h$ coherently, retaining
its angle and absorbing the radius with its integration
weight into the auxiliary factor. This gives the stated
purification by functions of $\theta$. With $b_I$ the
annihilator of the sample constant, put $\alpha=\sqrt l/c$
where $c=\int h$. On the projected vector $\Psi$,
$$
 \|(b_I^\dagger-\alpha b_h^\dagger)\Psi\|^2\le C_R .
$$
The difference mode has bounded norm, and its projection
onto the parent constant is $O_R(\delta)$ by the matching
integrals. Use the orthogonal occupation bound of (FL3)
and the creation commutator. This estimate does not
require a fixed parent count. After the coherent measurement,
$b_h^\dagger$ acts on the bra by $\bar z$.
In register sector $j+1$, creation in the local constant
acts on $\psi_j$ by $\sqrt{j+1-\mathcal N}$, with
$\mathcal N$ the excitation count. Replace this factor
by $\sqrt{Zpl}$ at bounded summed squared cost, using
$\mathbb E[(Y-Zpl)^2]\le C_R Z$ and
$\mathbb E[\mathcal N^2]\le C_R Z$ by parent cutoff
and orthogonal occupation. Replacing $\alpha|z|$ by
the same constant costs $O_R(1)$ in squared norm by
[the radial estimate](FLUCT_ANGLE.md#amplitude-and-branch-selection).
This proves the first line of (FR2), also at the lower
boundary using the output sector zero. Vectors outside
the count range are zero.

For the angular comparison the density in this projected
state is bounded by $C_R Z$. In fact a single mode supported
on numbers through $n$ has phase density bounded by $n+1$
after the radial integral, by Cauchy-Schwarz on the $n+1$
coherent amplitudes. Applying the radial filter changes
the projected law by $O_R(1/Z)$. To compare with (FA1)
before the parent projection, first use the **local**
occupied projection instead. It commutes with the remote
measurement. The low local label contributes only
$O_R(1/Z)$ filtered mass since the diagonal radial effect
commutes with both labels, and both the classifier error
and radial error have this order (including the high-count
probability). Replacing the local projection by the parent
one costs $O_R(Z^{-1/2})$ in measure norm by the vector
comparison. Thus the normalized angular law agrees with
the normalized (FA1) law in variation and entropy up to
$o(1)$, by the density caps. This proves the angle claims.

## From single effects to a joint law

For the diagonal blocks and mutual information alone we
can use the original state projected instead onto the
occupied label of a **fixed** smaller parent around the
sample, as in the vector proof of (FQ3). This parent
excludes the angle measurement for small $\lambda$.
The vector mismatch through $D$ is still $O_R(Z^{-1/2})$
and both count ranges in the two approximants lie below
$C_R Z$. Hence the change of the joint diagonal state is
$o(1)$ in integrated trace norm. For mutual information
the change is $o(1)$ too by taking $R$ slowly, since for
finite count range $m$ and variation $b$ the entropy
and the conditional entropy each change by at most
$b\log m+H_2(b)$ via the common part (valid also with
a continuous conditioning variable).

Use $A_j(\theta)$ for the smaller-parent diagonal densities
and $q$ for their angle marginal. Equation (FU1) for
each set of outcomes, with the negligible replacement of
the occupied projector, gives
$$
 \sup_E\sum_j\left\|\int_E
    \big(A_j(\theta)-q(\theta)A_j\big)\,du\right\|_1=o(1),
                          \qquad A_j=\int A_j(\theta)\,du.       \tag{FR3}
$$
Indeed any sequence of sets defines a sequence of remote
effects and the measured angle marginal supplies exactly
the selected mass after normalization.

We justify moving the norm inside the angle integral.
Form the rescaled count histograms centred at $Zpl$ and
with mesh $1/\sqrt Z$ as in (FQ2). Both families in (FR3)
can be approximated in integrated $L^1$ trace norm by
a **fixed finite-dimensional space of histograms in the
count coordinate with finite matrix values**, to arbitrary
accuracy in the limsup. First restrict to a fixed compact
range of the rescaled count by (FL3), and project to
fixed finitely many excitation vectors by compactness
of the marginal. The integrated projection cost is small
by Cauchy-Schwarz. For the grid approximation observe that
the integrated one-step trace difference is $O(Z^{-1/2})$.
In (FQ3) measure the remote mode on the auxiliary factors,
keeping the angle. The sum of the squared vector differences
integrated over outcomes is unchanged by this isometry.
Cauchy-Schwarz gives the trace bound for their reduced
outer products. Thus replacing the histograms by averages
on a fixed mesh of width $b$ costs $O(b)$, by telescoping
translations, independently of the angle resolution.
On this finite grid, each real or imaginary scalar entry
in (FR3) has $L^1$ norm tending to zero by selecting its
positive and negative sets. Equivalence of norms in
fixed dimension and removal of the approximations prove
the second line of (FR2).

## The entropy of the count conditional on angle

Let $P(j,\theta)=\operatorname{Tr} A_j(\theta)$, and compare
with $Q(j,\theta)=q(\theta)\operatorname{Tr} A_j$. These
two densities have identical angle marginal, variation
distance $b=o(1)$, a common second moment about $Zpl$
bounded by $C Z$, and
$$
 \int\sup_j P(j,\theta)\,du+
 \int\sup_j Q(j,\theta)\,du\le C/\sqrt Z .
$$
For the last bound telescope the one-step trace differences
just proved. Remove the pointwise common mass. For either
residual of mass $b>0$, the conditional entropy of its
normalized count given angle lies between
$$
       \tfrac12\log Z+\log b-C,\qquad
       \tfrac12\log Z+\tfrac12\log(1/b)+C.
$$
Use Jensen on the average conditional maximum for the
lower bound and the unconditional second moment with
uniform noise for the upper bound, as in (FL1).
The common-mass mixing cost is at most $H_2(b)$.
Thus the conditional entropies differ by $o(1)$. The
product law has the original marginal entropy, which
proves the final line of (FR2).

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
