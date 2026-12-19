# Stability of a single orbit of periodic product states

## Claim

**[Proved.]** Consider one-dimensional Hermitian spin rings
of finite site dimension with a fixed orthonormal site basis.
Fix a primitive basis word of length $b$, and take all
sufficiently long $L$ divisible by $b$. Write $P$ for the
span of the $b$ product translates. Count a failure at each
site where the next $b+1$ letters, including that site,
are not a subword of the infinite pattern. Let $D$ be the
sum of these diagonal indicators. Use the same rule for $b=1$.

Suppose a one-site translation-invariant Hamiltonian $H_0$
after a scalar subtraction obeys
$$
         H_0 P=0,\qquad H_0\ge gD,\qquad g>0 .
$$
Assume $H_0$ is a sum of commuting bounded-range terms of
**arbitrary strength** plus an exponentially local interaction
of uniformly bounded strength. The large terms need commute
only with one another. Here an interaction has exponential
bound $J$ if it is written on connected intervals with
$$
       \sup_x\sum_{I\ni x}e^{\mu |I|}\|\Phi_I\|\le J
$$
for some fixed $\mu>0$. Allow ring-dependent interactions
with these uniform bounds. Add any one-site invariant
Hermitian interaction $V$ of exponential bound $\delta$.

For sufficiently small $\delta$, independent of length
and of the commuting strengths, the lowest $b$ eigenvalues
of $H_0+V$ are separated from the rest by at least $g/2$.
They occur once each at momenta $2\pi j/b$. Their width
is $O_m(\delta L^{-m})$ for every fixed $m$. More precisely,
there is a unitary $U$ commuting with translation, carrying
$P$ to that band, and a scalar $a_L$ such that
$$
 \left|\left\langle v,
       \big[U^\dagger (H_0+V)U-a_L-H_0\big]v\right\rangle\right|
   \le C\delta\langle v,Dv\rangle+
                 C_m\delta L^{-m}\|v\|^2.                       \tag{1}
$$
The unitary preserves any fixed additional symmetry
commuting with both input operators. The strength and
range constants, $b$, $g$, and the site dimension are
held fixed. This is a gap stability result for one
translation orbit with **no internal data states**.
In particular the many-bit marker constructions do
not satisfy the product-space hypothesis.

The proof uses a spectral flow and a local decomposition
of a sum preserving $P$. Translation invariance is used
for cancellation of the vacuum energies. It is essential
that long clean intervals specify their phases and all
their letters.

## A relative bound for interactions preserving the product span

Suppose $Z$ is translation invariant, Hermitian,
$[Z,P]=0$, with interaction bounds
$$
         \sup_x\sum_{I\ni x}(1+|I|)^q\|Z_I\|\le C_q\delta
                         \quad\text{for every }q .
$$
Then $Z$ obeys the right side of (1) after subtracting
its common vacuum expectation. We give the details
because commutation of the sum does not require its
terms to preserve either global phase or local order.

Average the interaction over translations, preserving
the bounds. Discard intervals of length at least $L/8$
at total norm $O_m(\delta L^{-m})$ for arbitrary $m$.
On each remaining interval $I$ pad the support on each
side by $2b$ sites to obtain $J$. Let $P_J$ project
onto its $b$ perfect strings. Its complement is bounded
by the sum of failures internal to $J$ since a $b$-block
fixes the phase uniquely. Decompose $Z_I$ as follows.

* Terms with $1-P_J$ on both sides are bounded in absolute
  quadratic form by $\|Z_I\|$ times those failures.
* $P_J Z_I P_J$ is diagonal by the unchanged collars.
  Extend its value to the whole space as a function
  of the first $b$ letters of $J$, zero on unidentified
  blocks. The change is paid on $1-P_J$. Summing over all
  translations of this extension gives a constant plus
  a term bounded by $C_b\|Z_I\|D$ per orbit of intervals.
  Indeed average each translated function over $b$
  consecutive origins before summing. On any perfect
  length-$2b$ window this average is the mean of the
  $b$ phase values. A discrepancy requires a failure
  within that window.
* In $(1-P_J)Z_I P_J$ fix an incoming phase and split
  the outgoing vector by the first and last positions
  differing from the incoming word. These are orthogonal
  pieces. Each nonempty changed interval $K=[i,j]\subset I$
  supplies a rank-one substitution on $K$, conditioned
  on the prescribed letters of $J\setminus K$. Its norm
  is at most $\|Z_I\|$. Shorten this condition to the two
  $b$-site collars of $K$ only, extending by identity on
  the removed part. The difference has **both** ends
  outside $P_J$. At the input some omitted letter must
  have been wrong, and at the output the unchanged
  $b$-site collar fixes a phase contradicted by a changed
  endpoint. Pay this difference and its adjoint as in the
  first case. There are only $O_b(|I|^2)$ such pieces.

Now group the shortened substitutions by the actual
interval $K$ and incoming phase in global coordinates.
For each group the outgoing vector sum is the projection
of the short part of $Z$ applied to that global product
state onto words differing first and last at the endpoints
of $K$ and nowhere outside. These words are orthogonal
to all of $P$. Hence by $[Z,P]=0$ its norm is at most
the **total discarded norm**. The shortened operators
in this group have the same input and collars, so the
same norm bound applies to their sum as operators. At
most $bL^2$ groups and their adjoints occur. We can
absorb this polynomial into the arbitrary tail power.
All other payments sum to $C\delta D$ by the moment
bounds. The scalar is the short vacuum expectation
and may be replaced by the full one at the tail cost.
This proves the relative bound.
## Transport and closing the gap estimate

Set $H_s=H_0+sV$ for $0\le s\le1$. On an initial
interval with separation at least $g/2$ between levels
$b$ and $b+1$, choose a real even Schwartz function
$w$ of integral one whose smooth Fourier transform is
supported in $(-g/2,g/2)$. With
$\tau_r^s(A)=e^{irH_s}A e^{-irH_s}$ put
$$
 \begin{aligned}
 Y_s&=\int w(t)\tau_t^s(V)\,dt,\\
 K_s&=i\int w(t)\int_0^t\tau_r^s(V)\,dr\,dt,\qquad
 U'_s=K_s U_s,\quad U_0=I .
 \end{aligned}
$$
The generator is anti-Hermitian and preserves the stated
symmetries. Direct differentiation gives
$$
         \frac d{ds}(U_s^\dagger H_s U_s)
                     =U_s^\dagger Y_s U_s .
$$
In particular no estimate of a commutator times the
large diagonal cost is necessary. In an eigenbasis
$Y_s$ vanishes between the two spectral groups, by
the Fourier support. Differentiating the Riesz
projection, or using its off-block divided differences,
shows that $U_s^\dagger H_s U_s$ preserves the original
band $P$ throughout: the transported band projector
has zero derivative. Internal degeneracies do not
affect this computation.

Here are the locality bounds used in this step. This
is the spectral-flow method of
[Bachmann, Michalakis, Nachtergaele and Sims](https://arxiv.org/abs/1102.0842).
For the dynamical estimate we use
[Nachtergaele, Sims and Young, Theorem 3.1](https://arxiv.org/pdf/1810.02428#page=20)
for time-dependent interactions.

1. Remove the commuting part by the interaction picture.
   Conjugating any interval by this part enlarges its
   support at most by the fixed commuting range on
   each side, since the disjoint factors commute past
   everything in that conjugation. Norm is unchanged.
   Thus the remaining time-dependent interaction has
   uniform exponential bounds for all real times.
   The cited Lieb–Robinson bound applies with
   $F(r)=e^{-\mu' r}(1+r)^{-2}$ for $0<\mu'<\mu$.
   Summability and the convolution estimate are uniform
   on rings: at most two sites have each distance, and
   at least one leg in each convolution is at least half
   the direct distance, with the exponentials bounded
   by the triangle inequality. The interaction pair
   norm is bounded by the exponential interval sum.
2. Approximate an evolved term on $I$ by normalized
   partial trace onto its $\ell$-neighbourhood (tensored
   with identity). Averaging exterior site unitaries
   bounds the error by the sum of the corresponding
   single-site commutators. Thus it is at most
   $C(1+|I|)\|V_I\|\min(1,C e^{v|r|-\mu''\ell})$
   for a smaller exponent, allowing for the fixed
   enlargement. In both integrals split at
   $|t|=\mu''\ell/(2v)$, increasing $v$ to be positive
   if needed. The inner integration costs at most
   $|t|$ in the second. Schwartz tails and successive
   differences of the local approximants give all
   polynomial interaction moments for $Y_s,K_s$,
   bounded by $C_q\delta$. Indeed a fixed site can
   enter an enlarged support only if one of $2\ell+1$
   nearby sites met its initial interval.
3. Apply the same dynamical bound to the generator
   $iK_s$ over the unit parameter interval, now with
   $F(r)=(1+r)^{-p}$ for arbitrarily large $p>2$.
   Its pair norm is bounded by the moments just proved.
   The same partial-trace argument loses at most fixed
   polynomial factors for each requested moment, so
   $U_s^\dagger Y_s U_s$ retains bounds $C_q\delta$.
   All constants are independent of $L$, the commuting
   strengths and the length of the initial parameter
   interval, for $\delta\le1$.

Integrate to $s$. The difference
$Z=U_s^\dagger H_s U_s-H_0$ now satisfies the relative
bound above. Since $D\ge1-P$, the gap above the band
is at least $g-C\delta-2C_1\delta/L$. Fix $\delta$
so this exceeds $3g/4$ for all sufficiently long rings.
By continuity a first closing to $g/2$ is impossible.
This proves (1), the width by restriction to $P$, and
the momentum statement from the cyclic translation
representation on $P$.

## Provenance and scope

Analytic proof by Codex GPT-6, 2026-12-19. No independent
review. The two references supply the spectral-flow context
and the stated dynamical bound. The argument above gives the
periodic-word reduction and the gap bootstrap. There are
no numerical dependencies. The intended application is
the neutral gap of the [packed qubit phase](../qubit_cluster_20261219/PACKED_ORDER.md).
The theorem does not identify any critical infrared charge.
