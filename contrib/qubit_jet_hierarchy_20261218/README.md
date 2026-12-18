# Uniform nearest-neighbour qubit detunings through the first resonance motion

## Statement and limits

**[Proved]** Consider a one-site translation-invariant Hermitian
nearest-neighbour qubit bond on a fixed periodic chain. Use the
[physical bond convention](../qubit_fourth_20261218/README.md)
$$
 v n_0n_1+u n_0+
 (a n_0 b^\dagger_1+b' b^\dagger_0 n_1+
  p b^\dagger_0 b^\dagger_1+f b^\dagger_0+
  t b^\dagger_1 b_0+\mathrm{h.c.})
$$
modulo scalars and telescoping terms. Take real-analytic jets
in $\epsilon$ (a finite Taylor polynomial suffices to the
order considered). Let $v(0)=1$, every other coefficient
vanish at zero, $a_1\ne b'_1$, and $p_1=0$, where subscripts
denote Taylor coefficients. Put
$$
 \sigma=(a_1-b'_1)/2,\quad z_0=(a_1+b'_1)/2,\qquad
 q_0=(p_2-z_0^2)/\sigma^2 .
$$
There is no reality or reflection requirement on these
parameters.

Use the successive finite-volume low-energy hierarchy starting
at the no-adjacent-particles kernel. The branch condition is that
at each order **before** the target, the vacuum and all single
particles survive together in the lowest space. This is a
restriction on the direction of detuning. Keeping just some
momenta, or entering a finite-density sector at an earlier
order, need not satisfy it.

* Through any shell $h$ for which no primitive period has
  occurred through distance $2^{h-1}$, the first possible
  interaction at order $2h$ on the preceding space is a
  diagonal sum of pair penalties at
  $2^{h-1}<d\le 2^h$. Each is strictly positive except at
  the single possible period $m$ in that shell, where it
  vanishes. This holds also at generic complex $q_0$ with
  no finite period. A period means precisely
  $q_0=\tan^2(\pi k/m)$ with $0<k<m/2$ and $\gcd(k,m)=1$.
* At a period $m$ let $a_*=\lceil\log_2m\rceil$,
  $D=2^{a_*}$. At the first kinetic order $2a_*+2$ the
  entire interaction is the
  [hopping graph and consecutive-gap potential](../qubit_graph_20261218/README.md)
  multiplied by $|\sigma|^{2a_*+2}$, with its possibly
  complex displacement slope specified below. In particular
  the mixed contacts cannot be tuned independently at this order.
* At the target order only a scalar and the compression of
  the **one-body** terms $u,t,f$ can be added to the stated
  interaction. Earlier odd orders have no square contribution.
  These conclusions apply on rings $L>2R+2$, with $R=2^h$
  for a shell target and $R=D$ for the kinetic target.

Thus there is no extra direct two-particle label exchange at
the kinetic order on this branch, including arbitrary admissible
complex detunings. A one-step hop can still mix residues and
the field and slope can change particle number. Higher orders
and alternative low sectors remain possible. There is no
assertion of a bound on Virasoro $c$.

## Reduce the physical jets to a square and three one-body terms

Use the [moving-square identity](../qubit_fourth_20261218/README.md)
to match $v,a,b',p$ exactly by the positive multiple
$\gamma$ of the outer product specified by the bra
$(P,B,A,1)$. The real Jacobian in these seven variables is
the identity at the origin with $\gamma=1$. In particular
$A=\epsilon a_1+O(\epsilon^2)$, $B=\epsilon b'_1+O(\epsilon^2)$,
$P=\epsilon^2 p_2+O(\epsilon^3)$. The entire remainder is a
scalar plus $u,t,f$ differences. We first compute the square
alone, then justify when these differences enter.

Change the onsite basis to the two normalized columns
$(1,w),(-\bar w,1)$. Set the sum of the two mixed bra
entries to zero. Before normalization this equation is
$$
  (A+B)(1-|w|^2)+2w-2P\bar w=0 .
$$
The real implicit function theorem gives
$w=-z_0\epsilon+O(\epsilon^2)$. Divide by the new last
entry, absorbing its squared modulus into the prefactor.
The new bra is exactly
$$
   (s^2 q,-s,s,1),\quad
   s=\sigma\epsilon+O(\epsilon^2),\qquad
   q=q_0+O(\epsilon).
$$
Indeed the new first numerator is $P+(A+B)w+w^2$.
Both the basis change and the positive prefactor are identity
at zero. The slope for the kinetic formula is
$\alpha=q'(0)/\sigma$, so $q=q_0+\alpha s+O(s^2)$.
The square of each row in the graph formula means the
**squared modulus**, including for complex $\alpha$.

## The shell calculation with complex coefficients

Use the distance algebra with the formal parameter $s$.
No change of the real energy parameter to a complex axis
is needed. Divide row coefficients by powers of $s$ along
the original real path, then take absolute squares. The
polynomial version of the trigonometric quantities is
$$
 A_1=B_1=1,\qquad A_{d+1}=A_d-q B_d,\qquad
 B_{d+1}=B_d+A_d,\qquad c_d=A_d/B_d.
$$
The addition identities are unchanged, so the
[two distance identities](../qubit_dyadic_20261218/README.md)
hold by expansion, with $s$ in place of $r$. The signed
short-edge convention uses $c_{-d}=-c_d$ by reversing
the endpoints. For two legs pointing to the same side of
a shared endpoint, the needed difference identity follows
by subtraction, or by multiplying the shorter transfer
backwards **without dividing**. Explicitly for $u>v>0$,
$$
 c_u-c_v=-\frac{(1+q)^v B_{u-v}}{B_u B_v},
 \quad -c_uc_v-q=-\frac{(1+q)^v A_{u-v}}{B_u B_v}.
$$
These hold even at $q=-1$. The roots of $B_d$ are exactly
the distinct $\tan^2(\pi j/d)$ for $1\le j<d/2$, by
expanding $(1+i\sqrt q)^d$ for positive $q$ and counting
the degree $\lfloor(d-1)/2\rfloor$.

At shell $h$ let $R=2^h$. To have energy $O(|s|^{2h})$
one must exclude every pair through $R/2$ at order zero.
The shortest-pair construction gives the converse, since
all the divisors through $R/2$ are regular. The induction
only uses absolute-value bounds and the addition identities.
Now apply the [scaled row variance](../qubit_graph_20261218/README.md)
for $h$ steps, with initial rows divided by $s^h$.
At the final step retain $C_d$ instead of $R_d=C_d/B_d$,
so even a zero of $B_d$ causes no division. The final
insertion multiplier in squared norm is
$1/|B_uB_v|^2$ for $u+v=d$; earlier ones are
$|c_u+c_v|^2$. The final row at $T$ is just $B_d(q_0)x_T$.
Only $T$ with all gaps greater than $R/2$ can contribute.
No such edge has interior occupied sites, and its exterior
is invisible to all preceding scales. Thus its weight is the
isolated endpoint weight, strictly positive by the balanced
split induction in the [potential proof](../qubit_graph_20261218/POTENTIAL.md).
Multiplying by $|B_d(q_0)|^2|\sigma|^{2h}$ gives the asserted
pair coefficient. The necessity and sufficiency bounds
after this shell still hold with its one possible resonance,
because $C_m=O(s)$ there.

At the kinetic step $q_0$ is a real primitive root.
The same variance argument now uses the extra resonant
row $C_m/A_m(q_0)$ and
$\partial_q B_m/A_m=m/(2q_0(1+q_0))$ at the root.
All limiting coefficients except the slope are evaluated
at $q_0$. The weighted minimizations are valid for complex
amplitudes. This proves exactly the graph formula stated above.

## Why lower-order physical counterterms cannot hide

At the first order $j$ of a nonscalar difference from the
matched square, the new coefficient is its compression to the
previous limiting low space. Indeed on a fixed ring the
earlier eliminated blocks have gaps at least of order
$\epsilon^{j-1}$ for $\epsilon>0$. In the analytic basis
separating those blocks for the square, the off-block difference
is $O(\epsilon^j)$, so feedback starts at
$O(\epsilon^{2j-(j-1)})$. The low basis at zero is unchanged.
For $j=1$ use the finite gap of the blockade. Scalar shifts
are subtracted equally on the whole space.

At each earlier shell the square coefficient is zero on
the vacuum and singles, and at intervening odd orders the
surviving coefficient vanishes by positivity for both signs
of $\epsilon$. If the branch condition holds, the compression
of the difference there must be scalar. Its vacuum-to-single
entry reads the field, its single-to-adjacent-single entry
reads the hopping and the single diagonal relative to vacuum
reads the chemical potential. Thus all three differences
vanish identically at that order. Induction through the
orders before the target proves the transfer. At the target
these terms need no longer vanish and have exactly their
direct compression.

## Reproduction and provenance

Codex (GPT-6), 2026-12-18. Analytic proof combining the
moving-square argument, unitary reduction and distance
recursion. No independent review is claimed. This extends
the [fourth-order result](../qubit_fourth_20261218/README.md)
and the admissible sixth-order tests in
[mobile labels](../qubit_mobile_labels_20261210/README.md).
Run `python3 shells.py` with SymPy here (under one second).
It checks the seven generic real pair coefficients through
distance eight symbolically against the
[earlier formulas](../qubit_resonance_hierarchy_20261116/HIGHER_ORDER.md).
The symbolic test uses rational functions, so removable
singularities at a special input should be simplified before
substitution.
