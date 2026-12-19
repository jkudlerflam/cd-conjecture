# Interacting spin comparison at a cubic zero

**[Proved.]** Consider a free chain $X_t$ with **two Majorana
coordinates per cell**, a fixed range and uniformly bounded
coefficients, in the [spin and parity conventions](README.md).
Let $0<t<1$ tend to zero. Put
$$
      K_t=X_t+t^2 V_t+R,\qquad \|R\|\le C J t^4 ,
$$
where $V_t$ is any uniformly bounded fixed-range translation
sum of even spin terms. Use the following hypotheses for
the free symbol, also after bounded fixed-range quadratic
changes of size $O(t^2)$ with the same symmetries. It
suffices to allow the range of quadratic terms produced
by Wick ordering $V_t$ and a large enough fixed bound
for their coefficients.

1. The count of modes through absolute energy $y$ on each
   mesh is at most $C(1+J\mu_t(y))$ where
   $\mu_t(y)=\min(y^{1/3},y/t)$. Each mesh has some
   mode at energy at most $C(t/J+J^{-3})$.
2. For $y\ge t^{3/2}$ all such modes lie within
   $C y^{1/3}$ of zero momentum except for at most
   $C(1+Jy)$ modes.

An example is the [lower cubic endpoint of a three-state
chain](../d3_six_20261219/CUBIC.md). Constants below do not
contain logarithms from the cubic count.

## A free reference chosen in its own sea

There is a fixed-range $Y_t=X_t+t^2 A_t$ where $A_t$ is
the scalar and quadratic part of $V_t$ Wick ordered in
the infinite **$Y_t$** sea. Any such bounded choice below
will work. Indeed these parts have coefficients bounded
by a constant depending only on the interaction bound
and range, since contractions have norm at most one.
Use a closed ball of this radius in the real space of
allowed quadratic coefficients. The Wick map from the
ball into itself is continuous. The count passes to
the bulk by Riemann approximation with an arbitrarily
small increase of the cutoff, so zero energies have
measure zero. The negative projection is therefore
continuous almost everywhere under changes at any
given parameters, enough by bounded convergence.
Apply Brouwer's fixed point theorem and include the
scalar in ordinary coordinates afterwards.

Let $\mathcal E$ be the mean excitation energy per cell
of any state above the unrestricted $Y_t$ mesh seas,
averaged with its parity weights. Then
$$
 \begin{aligned}
 J^{-1}|\langle V_t-A_t\rangle|
   &\le C(\sqrt{\mathcal E}+J^{-2}),\\
 J^{-1}\langle N_Y\rangle
   &\le C\left(J^{-1}+
           \min(\mathcal E^{1/4},\sqrt{\mathcal E/t})\right).
                                                               \tag{28}
 \end{aligned}
$$
Here $N_Y$ counts the corresponding quasiparticles.
The second bound follows by splitting at energy
$\mathcal E^{3/4}$ or $\sqrt{t\mathcal E}$ and using
the count. Use a limit at zero.

## The quartic estimate without a logarithm

Work on either mesh and write $e$ for the state's
excitation density there. The [uniform variation
lemma](MOVING.md#two-automatic-variation-bounds) gives
$O(1/J)$ errors in fixed-distance sea contractions,
including the bounded number of zero modes. Choose a
Gaussian vacuum on the full Fock space in this seam.
Rewriting the infinite Wick remainder in the mesh
vacuum gives scalar, quadratic, and higher normal
coefficients of sizes $O(J^{-2}),O(J^{-1}),O(1)$
respectively by [contraction differences](README.md#changing-the-sea).
The estimates below use spatial means of absolute
expectations. Thus bounded position dependence of
these coefficients is harmless.

In a normally ordered word of degree $d$ restrict
every field to absolute energies through $y$. Subtract
the same product with cutoff $y/2$, telescoping one
field at a time. After creation and annihilation expansion,
move the field from the shell to the outer side, left
for creation and right for annihilation. Since the product
is normal ordered only fermionic signs occur. Its state
factor is bounded in spatial root mean square by
$C\sqrt{e/y}$ via the [translated frame estimate](README.md#a-local-estimate-with-three-energy-cutoffs).
Each other field has norm at most
$C(\mu_t(y)+J^{-1})^{1/2}$. These facts also hold for
fixed finite differences of coordinate fields.
Work down dyadically from above the bandwidth.

For $d=2$ stop at a cutoff comparable to
$\max(e^{3/4},J^{-3})$. The sum is bounded by
$C(e^{1/4}+J^{-1})$ using $C\sqrt e\,y^{-1/3}$
per scale and the unexpanded norm at the bottom.
This also holds if the stopping cutoff exceeds the
bandwidth. Multiplying by $O(J^{-1})$ suffices for (28).

For $d\ge4$ stop when $\mu_t(y)$ is comparable to
$1/J$, paying $O(J^{-2})$ for everything left.
The terms with $y<t^{3/2}$ cost at most
$C\sqrt e\, y/t^{3/2}$ per scale and sum geometrically.
For the higher shells the direct estimate is only
$C\sqrt e$ per scale. Use the following cancellation
**before** subtracting consecutive cutoffs.

At either cutoff write a Majorana coordinate at shift
$a$ from the start of the word as the same coordinate
at the start plus its difference. The full normal
product, before separating creation types, is alternating
and multilinear in the fields by the CAR. Hence it
vanishes with any two identical fields. There are
only two unshifted coordinates, so every surviving
product has at least $d-2$ difference fields.
This expansion uses the same physical positions at
both cutoffs, with the seam continued in the usual way.
On subtracting and telescoping, at least one difference
field remains among the $d-1$ factors estimated in norm.

The norm of that field at either cutoff is at most
$$
     C y^{1/6}\left(y^{1/3}+(J y^{1/3})^{-1/2}\right).
$$
Indeed the Fourier multiplier $e^{ika}-1$ costs
$O(y^{1/3})$ on the main arc and the exceptional
modes cost $O(\sqrt{y+J^{-1}})$ in norm. For the lower
cutoff one can always use the higher cutoff's set.
The factor in parentheses improves the direct bound.
Both parts sum geometrically from opposite ends of
the range $J^{-3}\lesssim y\lesssim1$. This proves
the first inequality of (28) by averaging the two
parity estimates.
## Consequences for energies and states

Let $E_*$ be the operator giving the unrestricted sea
energy in each parity sector of $Y_t$, possibly different
in the two sectors. For $0<\theta\le1/2$, (28) gives
the two form bounds
$$
 -B_\theta\le K_t-Y_t\le B_\theta,\qquad
 B_\theta=\theta(Y_t-E_*)+CJ(t^4/\theta+t^2/J^2).               \tag{29}
$$
In each sector the physical parity can be attained by
at most one quasiparticle, costing $C(t/J+J^{-3})$.
Thus $0\le\min Y_t-\min E_*\le C(t/J+J^{-3})$.
Taking a trial vacuum corrected this way, (29) shows
that any state within $J\varepsilon$ of the minimum
of $K_t$ has
$$
       \mathcal E\le C(\varepsilon+t^4+t/J^2+J^{-4}).           \tag{30}
$$
In particular for $\varepsilon=0$ the density in (28)
is $O(t^{3/2}+1/J)$ by separating $J\sqrt t\ge1$ and
$J\sqrt t<1$.

For temperature $u>0$ the free drop of $K_t$ from its
ground energy per cell is bounded by
$$
 C\left(\min(u^{4/3},u^2/t)+u/J+t^4+t/J^2+J^{-4}\right).        \tag{31}
$$
Indeed apply the lower form bound at $\theta=1/2$,
sum over unrestricted occupations on both meshes
and use the count by integration. The mesh sea
offsets are bounded below by $\min E_*$. The upper
trial just used completes (31). For Gibbs states
one can take the right side of (31) times a constant
for $\varepsilon$ by applying the variational inequality
at $2u$.

In thermodynamic limits write $D_K,D_Y$ for the respective
free drops per cell. Then
$$
 (1+\theta)D_Y(u/(1+\theta))-Ct^4/\theta
 \le D_K(u)\le
 (1-\theta)D_Y(u/(1-\theta))+Ct^4/\theta .                     \tag{32}
$$
Both mesh sea densities tend to $e_Y$ and the ground
density of $K_t$ differs by $O(t^4)$ from $e_Y$ if
defined. Imposing parity costs at most the energy of
one mode and $u\log 2$ in the total free comparison,
by toggling that mode. Thus (29) proves (32). The
argument also bounds subsequential limits.

Finally if $J\sqrt t\gtrsim1$ and $Jt^{3/2}\to0$,
the eigenvalues below any fixed upper bound of
$$
        (J/t)(K_t-\min K_t),\qquad (J/t)(Y_t-\min Y_t)
$$
agree in order with $o(1)$ errors, including every
index below the bound in either list. Their exponential
traces at each fixed positive inverse temperature differ
by $o(1)$. In (29) use
$Y_t-E_*\le Y_t-\min Y_t+C t/J$, and choose
$\theta\to0$ with $J^2t^3/\theta\to0$.
The scaled additive cost vanishes. Apply the min-max
principle, including the lowest level. The free traces
are bounded even at half the exponent by the same count,
since $J\mu_t(t z/J)\le z$. The bounds (29) then give
uniform tails for both traces. This statement uses
ring minima throughout. A comparison to bulk centering
would also need the mesh sea offsets on this scale.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
