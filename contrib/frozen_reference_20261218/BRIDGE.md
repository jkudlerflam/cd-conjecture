# Changing the low cutoff along an actual reference trajectory

**[proved]** An optional second route to assumption 3 in
[TRANSFER](TRANSFER.md). The direct application there only needs
PSS Proposition 5.3. Here one can instead start with an actual
trajectory using a fixed velocity metric. There is no iteration of
small additive errors in the velocity or the wave function.

## An exact two-step identity

Temporarily suppress rescaling. Write $D_i$ for the diagonal, physical
inverse kinetic symbol, including the wave function, at a low cutoff
$c_i$. Use real positive $Z_i$ and $D_i=Z_i(ik_0+v_i k_1)$ in
each branch. A difference of two such symbols in an interaction denotes
the quadratic $\psi^+(D_j-D_i)\psi^-$. Take the Gaussian expectation
with $\langle\eta^-\eta^+\rangle=P$. Write
$W_P(U)(\psi)=\log E_P\exp U(\psi+\eta)$ modulo a scalar. For any
nearby prescribed $D_j$ define

$$
 T_{ij} V=W_{P_{ij}}(V+D_j-D_i),\qquad
 P_{ij}=\frac{c_i}{D_i+c_i(D_j-D_i)}-\frac{c_j}{D_j}.       \tag{1}
$$

Assume the support of $c_j$ lies in the plateau $c_i=1$. Then
$P_{ij}$ is smooth on a shell and agrees with the absorbed shell.
On a true step $D_j-D_i$ cancels the extracted quadratic of $V$.
The freedom to prescribe a different $D_j$ will be useful.

For three nested cutoffs,

$$
                      T_{12} T_{01} V=T_{02}V               \tag{2}
$$

on fields supported by $c_2$. The intermediate kernel need only be
known on fields supported by $c_1$. These restrictions include
neighborhoods of zero and determine the full local Taylor data.
The same conclusion holds between any two paths with these endpoints.

To prove (2) use Gaussian completion for an added diagonal quadratic
$A$, with $M=(1-PA)^{-1}$,

$$
 W_P(U+A)(\psi)=\psi^+ A M\psi^- + W_{MP}(U)(M\psi).
                                                               \tag{3}
$$

Here $M$ acts on both signs, transposed on the dual slot.
This follows by shifting the Gaussian of inverse $P^{-1}-A$ in
the linear cross terms. Polynomial continuation gives the identity
for zero covariance entries. The addition rule is
$W_R(W_S(U))=W_{R+S}(U)$ modulo scalars.

Put $A=D_2-D_1,\ U=V+D_1-D_0$, and $M_{i2}=(1-P_{i2}A)^{-1}$.
Apply (3) to the last step of each side of (2). On the support of
$c_2$ both $P_{12}$ and $P_{02}$ equal $(1-c_2)/D_2$ and $P_{01}$
vanishes. Thus the external factors and added quadratic agree. For
the internal covariances one needs

$$
 P_{01}+M_{12}P_{12}=M_{02}P_{02}.                           \tag{4}
$$

It holds there by the same identities. Where $c_2=0$ the two
terms $M_{12}P_{12}$ and $M_{02}P_{02}$ are respectively $c_1/D_1$
and $c_0/[D_0+c_0(D_1-D_0)]$. This proves (4) everywhere.
No small-denominator estimate on a low propagator is needed in (4).
The displayed low fractions here occur only off the final plateau.

These equalities hold first on finitely many antiperiodic momentum
modes. Equivalently, expand in the input interaction at fixed kinetic
symbols and cutoffs, taking the small quadratic shifts by (3). All
the combined covariances are smooth annular symbols. For each coefficient
the fixed-order Wick identities pass to the plane by momentum integration
on compact sets. The fields can be tested inside the final support.
For measure kernels with a position moment their Fourier functions
are continuous times momentum polynomials. One can first truncate
the degrees. Absolute convergence for small interactions, also when
a small derivative quadratic is included, follows from the connected
estimates in [SHELL](SHELL.md) for the one or two steps at hand.
The finitely many dilation ratios may be any fixed numbers at least
two in going from high to low scale. On the short compositions above
one can also use extra field radius on the input or the dilation
slack on the first step. This gives the identities for the small
kernels used below. The cutoff arguments are held **real and fixed**
during this proof. They may be chosen by an update rule once the
identity is established.

## Transfer of actual tubes

Use $j=0,1,\ldots$ in the direction of decreasing scale
$s_j=2^{-j}$. Suppose a source-free plane trajectory with fixed
metric near the bare real $v$ has nested smooth dyadic cutoffs,
uniform annular bounds and the normalization of [SHELL](SHELL.md).
Assume that at every step
$g_j=ta+o(t)$ and $v_j=v+O(t)$, uniformly in the duration, and
$\|y_0\|=O(t),\ \|(I_0)_{\ge6}\|=O(t^2)$ with the stated symmetries.
All constants can depend on $a,v$. Then throughout this trajectory
$\|y_j\|=O(t)$ by contraction and quadratic forcing.
Also $\|(I_j)_{\ge6}\|=O(t^2)$ by the degree splitting at the end
of [TRANSFER](TRANSFER.md). These estimates work unchanged for
fixed angular cutoffs. In particular $Z_{j+1}/Z_j=1+O(t)$ per
branch, even if $Z_j$ itself eventually leaves every compact set.

Start with this same initial action and perform a true first step
to a new cutoff with the updated velocity, then continue with the
moving scheme (1) of SHELL. Use hats for the new trajectory. Choose
the new scale $\hat s_j=q s_j$ for $j\ge1$, with a fixed $0<q\le1$
so that each new support lies inside the **old** preceding plateau
for velocities sufficiently close to $v$. The new supports also lie
inside the new preceding plateaus. Only the initial step in the new
trajectory need have a different dilation from two. All comparisons
from old to new have a single fixed dilation $2/q$.
Both schemes have $D_0=\hat D_0$ and $D_1=\hat D_1$.
Omit the initial step from the final sequence of moving steps.

Define, separately on each branch, the dimensionless discrepancy
in kinetic coefficients

$$
 D_j=Z_j(ik_0+v_j k_1),\qquad
 \hat D_j-D_j=Z_j(i\delta_{0,j} k_0+\delta_{1,j} k_1).
$$

We prove $\delta_j=O(t)$ by induction. Compare the new action at
$j$ with a **single** step from the old state at $j-1$ directly
to $\hat c_j,\hat D_j$. They coincide on the new support. For
$j=1$ this is the definition. For the induction use (2) from old
$j-2$ through either version of $j-1$ to new $j$. The equality
at the intermediate support suffices because the last shell and
external fields are supported there. In particular one need never
sum the errors in two different representations outside the supports.

In units of $\sqrt{Z_j}\psi$, that single step starts, after
absorption, with

* the local quartic $g_{j-1}$,
* the old normalized remainder, of size $O(t)$ and of size $O(t^2)$
  in degrees at least six,
* the added quadratic $+i\delta_{0,j}k_0+\delta_{1,j}k_1$.

For small $\delta_j$ its covariance obeys the same shell estimates,
with constants depending on $q$. The derivative coefficient of the
output potential in these units is
$\delta_j+O(t+|\delta_j|^2)$. A single quadratic with two external
legs passes through unchanged. A contracted single quadratic is
scalar. The factor under any dilation for that derivative is one.
All higher connected terms cost $O((t+|\delta_j|)^2)$.
Consequently the **next** true absorption in physical units gives

$$
 \hat D_{j+1}=\hat D_j-Z_j\big[\delta_j+O(t+|\delta_j|^2)\big]
              = D_j+Z_j O(t+|\delta_j|^2) ,
$$

where a bracket stands for a pair of inverse derivative coefficients.
Since $D_{j+1}-D_j=Z_j O(t)$ and $Z_j/Z_{j+1}=1+O(t)$,

$$
             |\delta_{j+1}|\le C(t+|\delta_j|^2).
$$

Starting with $\delta_1=0$, the ball $|\delta_j|\le 2Ct$ is
invariant at sufficiently small $t$. This also justifies the support
and covariance bounds used along the induction.

The raw local quartic of the same bridge in the $Z_j$ units is
$g_{j-1}+O(t^2)$. Its linear term cannot get a contribution from a
quadratic or an irrelevant four-leg word. Single inputs of higher
degree already cost $O(t^2)$. Converting it to $\hat Z_{j+1}$ units
costs a relative $O(t)$, so $\hat g_j=ta+o(t)$ and
$\hat v_j=v+O(t)$ uniformly. The actual new irrelevant representation
can be iterated in its own norm by the contraction of SHELL, starting
with the first step of size $O(t)$, with higher degrees $O(t^2)$.
Only the marginal coefficients needed the support comparison. This
finishes induction for arbitrarily many steps.

This implication also works for any old nested scheme with the
stated bounds. It transfers an actual near-bare trajectory, **not**
a frozen-history inequality. The latter follows by applying
[TRANSFER](TRANSFER.md) to the new trajectories.
