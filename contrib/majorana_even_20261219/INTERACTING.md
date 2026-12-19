# Two spatial logarithms for the interacting spin interval

**[Proved.]** Use the [second-order spin hypotheses](SECOND.md)
and assume the [pencils (20)](CROSSOVER.md) have transverse
real roots, possibly none. Put $u=|t|$ and count branches
with multiplicity, $d_0$ in the original symbol and $d_1$
at the real pencil roots. For a translation-invariant spin
state at excess energy density at most $\varepsilon$ above
the unrestricted ring minimum, with natural logarithms,
$$
 \begin{aligned}
 S(\ell)&={d_0\over12}\log(\min(\ell,1/u))
         +{d_1\over12}\log(1+\ell u)+o(\log\ell),\\
 &\qquad 1\ll\ell,\qquad
        \ell(\sqrt\varepsilon+u^{11/10}+1/J)\longrightarrow0 .
 \end{aligned}                                                  \tag{26}
$$
For translation-invariant Gibbs states use $T$ in place
of $\sqrt\varepsilon$. Thermodynamic limits of such states
may be taken first. The reference with $u=0$ uses the
limiting logarithms.

For example at $h=\eta g$ in the [interacting qubit
example](CROSSOVER.md#interacting-qubit-illustration),
for $1\ll\ell\ll |g|^{-11/10}$ in invariant ground limits,
$$
 S(\ell)=
 \begin{cases}
  \tfrac16\log\ell+o(\log\ell), & \eta=16/(3\pi),\\
  \tfrac16\log(\min(\ell,1/|g|))+o(\log\ell), & \eta\ne16/(3\pi).
 \end{cases}
$$
These distinguish leading logarithmic slopes over moving
scales. In particular the second formula does not assert
a bounded additive error or a fixed-coupling area law.

## Occupations in the rotated state

Use the translation-invariant rotation of (15). The
$Y$ excitation energy density of the rotated state
satisfies
$$
 \mathcal E\le C\left(
  \varepsilon+u^{11/5}+J^{-2}
            +[d_1=0]\,u/J\right).                              \tag{27}
$$
Indeed in the lower bound of (15) absorb half the
excitation energy. For an upper trial the cost of
correcting vacuum parity in a mesh is at most
$C(J^{-1}+u^2)$ in total when a real root exists,
by the expansion near that root. Otherwise use
$C(J^{-1}+u)$. The sea energy differs from its bulk
line by $O(1/J)$ in either case. These bounds and
$u^2/J\le u^4+J^{-2}$ give (27).

For the Gibbs claim, the same lower form bound and
the [mesh count](CROSSOVER.md#one-particle-estimates)
give the upper bound $C(1+J(T+u^2))$ for the free log
trace at a fixed multiple of $T$ centred at each mesh
sea, including both meshes. The Gibbs excess per cell
is bounded by twice the free-energy drop at $2T$, so
(27) holds with $\varepsilon$ replaced by $T^2$ after
changing $C$. Here $T/J+Tu^2\le C(T^2+J^{-2}+u^4)$.

Dephase parity after rotation and condition on each
sector. These steps cost at most $2\log 2$ in averaged
interval entropy. Counting modes below
$b=\sqrt\varepsilon+u^{11/10}+1/J$ and using (27)
on the rest gives mean $Y$ quasiparticle density at
most $C b$. If $d_1=0$ and $u>b$, use instead the gap
$c u$ of the quadratic symbol by invertibility of
the pencils on the real axis and separation elsewhere.
This handles the term $u/J$ also when $Ju$ is large.

For each sector double the even fermion state with an
independent identical copy. Combining corresponding real
Majoranas as $(\gamma^{(1)}+i\gamma^{(2)})/2$ gives
complex fermions with excitation symbol $h+t m$.
The total occupation of particles above and holes below
the sea corresponds to the sum of the two original
occupations. Evenness makes the restriction to an interval
the product of the restricted copies up to the local
change of fermion coordinates. Its entropy is twice
the original one. The possible special zero polarizations
affect at most a bounded number of modes.

We can take the particle and hole split in the doubled
state using the reference $P^\sharp$ of
[the two-scale calculation](TWO_SCALES.md). Indeed
$$
         {1\over J}\|P^\sharp-P_t\|_{\rm HS}^2
                            \le C(u^2+J^{-1}) .
$$
Only the inner arcs differ. The gapped frame changes
by $O(u)$ and the soft matrix by $O(u^2)$ from its
pencil in that frame. At distance $a$ from the nearest
rescaled root position $q+t z$ the opposite-sign
leakage is at most $C\min(1,u^2/a)$ by transversality
and the eigenvector equations, using $a=u$ when there
are no real roots and capping it at $u$ otherwise.
Squaring and summing gives the stated estimate. Thus
the squared triangle inequality for the old and new
annihilation parts bounds the new mean excitation
density by $C b$.
Apply [the interval excitation argument](../d8_scaling_20261218/ENTROPY.md#step-3-control-only-the-modes-carrying-the-logarithm)
to this doubled state. Its estimates are uniform here
because the boundary trace bound and mesh approximation
in (25) are uniform. In detail, the modes of restricted
covariance with both occupations above fixed $\eta>0$
number $O_\eta(\log\ell)$. On their normalized particle
and hole spans the mean excitation count is
$O(\ell b/\eta)=o(1)$ by twisted translation, averaged
over the sector weights. Projecting there onto the
vacuum and using entropy continuity on these modes
costs $o(\log\ell)$. In the remaining modes the actual
minority probabilities are bounded by twice the
reference minority plus twice their local excitation
contributions of total mean $O(\ell b)$. The reference
tail has entropy at most $o_{\eta\to0}(1)\log\ell+
o(\log\ell)$ by $h_2(x)/\sqrt{x(1-x)}\to0$ at the
ends and the mesh estimate. The added occupation costs
$o(\log\ell)$ by concavity. Subadditivity and the reverse
triangle bound on bipartite entropies prove the same
leading entropy as (25). Divide by two.

## Returning through the rotation

Here one cannot simply multiply a whole-interval trace
distance by the number of cells. Write $p=u+1/J$,
$\rho=p^{1/10}$, and split $S$ in (12) into internal
and external terms $S_0$ and the terms $S_\partial$
meeting both sides of the interval. From (13)
$$
 \|S_\partial\|\le C\rho^{-2},\qquad
 \|[S_0,S_\partial]\|\le C\rho^{-4}.
$$
Indeed a boundary term of length $l$ has $O(l)$
possible starts and $O(l+m)$ overlapping terms at
length $m$. The unitary differs in norm from
$e^{tS_0} e^{tS_\partial}$ by $O(u^2\rho^{-4})$ by
integrating the commutator twice. The first factor
does not affect the interval entropy. In the second
factor keep only terms through length $a=\lceil
p^{-1/4}\rceil$. By (13) the discarded unitary error
is at most $C u a^{-5}\rho^{-7}$. Both errors times
$\ell$ vanish since $\ell p^{11/10}\to0$.

The truncated boundary unitary changes the state in
trace distance by at most $C u\rho^{-2}$ and leaves
the interval interior outside the boundary strips
unchanged. For a subregion $A$ consisting of the strips
inside the interval and $B$ the rest, the change of
$S(A|B)$ at distance $\delta$ is at most
$2\delta\log\dim A+2(1+\delta)h_2(\delta/(1+\delta))$.
For instance equate the mixtures obtained by adding
the negative and positive parts of the state difference
to the two states respectively. Each conditional
entropy of mixing differs from the mean by at most
the mixing entropy by applying the ordinary mixing
bounds to $AB$ and $B$. Use $|S(A|B)|\le\log\dim A$.
The cost is $o(1)$ since $\log\dim A=O(a)$.
Thus the unrotated interval has (26) as claimed.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
