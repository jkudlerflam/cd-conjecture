# Uniform second-order comparison at a moving free reference

**[Proved.]** Let $X_b$ be a family of free spin chains as
in [the even theorem](README.md) with common range, cell
size and bounds on the coefficients. Require uniformly in
$b$ on both parity meshes and in bulk:

* The count of modes of absolute energy through $a$ is at
  most $C(1+Ja)$ in finite volume and at most $C a$ in
  normalized momentum measure. Some mode has energy
  at most $C/J$ in each mesh.
* The negative spectral projections have uniformly bounded
  variation on the momentum circle. At grid zeros pure
  vacuum conventions may be used as in [the local probe
  proof](SEA.md).

Take bounded fixed-range translation sums $V_b,Z_b$ of
even spin terms and an arbitrary remainder with
$\|R\|\le C J |s|^{11/5}$. Let
$$
 K_b=X_b+s V_b+s^2 Z_b+R,\qquad
 Y_b=X_b+s A_b ,
$$
where $A_b$ consists of the scalar and quadratic Wick
terms of $V_b$ at the $X_b$ sea. Then
[the rotated estimate (15)](SECOND.md) is uniform with
$p=|s|+1/J$, using the corresponding $B_{2,b}$ of
(17). In particular the thermodynamic ground density
is $e_{Y_b}+s^2 B_{2,b}+O(|s|^{11/5})$ when defined.
A bounded list of fixed-range perturbation densities
may vary independently with $b,s$.

To verify, the free field norm estimates, contraction
changes and weighted excitation estimates of (2) and (19)
use only the plane-wave normalization, count and bounded
variation. For the changes of sign projection from $X_b$
to $Y_b$ use
$\min(1,C|s|/\mathrm{dist}(0,\mathrm{spec}(h_b(k))))$
and dyadic summation by the original count. This gives
mean squared change $O(p)$ and mean absolute change
$O(p\log(2/p))$ uniformly. The integrated vacuum spectral
mass of each high Wick degree in (17) uses the same
count, hence its small-energy tail bound is uniform.
The Riemann limit for that identity need only hold at
each parameter separately. Both (11) and (13) use just
the uniform variation, coefficient and range bounds.
These are all parameter-dependent estimates in
[the second-order proof](SECOND.md). The sea quadrature
uses the uniform second derivative bound of the symbols.
The parity correction for $Y_b$ costs at most $C p$
by the mode assumption for $X_b$.

## Spectra and temperature

Suppose in addition that the $Y_b$ count through $a$
is at most $C(1+J(a+\delta))$ with $\delta=O(|s|^{11/10})$
and some mode in each mesh has absolute energy
$O(1/J+\delta)$. These hypotheses can hold even when a
pair of old zeros annihilates. Then the centred level
and trace result (23) holds uniformly as
$J|s|^{11/10}\to0$, $J\to\infty$. For $|s|^{11/10}\ll T\ll1$,
$$
       f_{K_b}(0)-f_{K_b}(T)=
            f_{Y_b}(0)-f_{Y_b}(T)+o(T^2).
$$
Indeed use [the form comparison (24)](CROSSOVER.md#spin-comparison).
The extra count gives uniform scaled traces and a uniform
bound $C T^2$ on the quadratic free drop at temperatures
comparable to the indicated $T$, by integrating against
the count. Thus a relative $o(1)$ temperature change
affects the drop by $o(T^2)$ by concavity. The same
argument as in (27) gives the rotated excitation energy
bound $C(\varepsilon+|s|^{11/5}+J^{-2})$ for states
at excess density $\varepsilon$, and for Gibbs states
with $T^2$ in its place.

## Entropy transfer

Take the doubled complex sea of $Y_b$ and suppose that
for $1\ll\ell$, $\ell(\sqrt\varepsilon+|s|^{11/10}+1/J)\to0$
there is a momentum projection $P^\sharp$ with uniformly
bounded variation and
$$
           J^{-1}\|P^\sharp-P_{Y_b}\|_{\rm HS}^2
                         \le C(|s|^{11/10}+1/J)                 \tag{33}
$$
on either mesh. Then invariant spin states in the preceding
energy window have interval entropy
$$
             \tfrac12\operatorname{Tr}h_2(C_\ell^\sharp)
                                         +o(\log\ell)
$$
where $C_\ell^\sharp$ is the **line** restriction of this
projection. This also holds with $T$ for $\sqrt\varepsilon$
in invariant Gibbs states. Indeed the mean number density
of rotated excitations is
$O(\sqrt\varepsilon+|s|^{11/10}+1/J)$ by the count and
energy bound. The squared triangle inequality transfers
it to (33). Uniform variation gives the boundary trace
norm $O(\log(2\ell))$ by the [rank-one integral](TWO_SCALES.md#boundary-moments)
and the mesh trace error $O(\ell/J)$. These bounds and
[the interval argument](INTERACTING.md) suffice, including
the boundary rotation estimate with $p=|s|+1/J$.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
## Two automatic variation bounds

For fixed matrix size and trigonometric degree the
variation hypothesis on the free sea is in fact automatic.
A related useful estimate is the following. For two such
symbols differing by at most $d$ in uniform norm, the
difference of their negative eigenvalue sums has total
variation $O(d)$. Thus the difference of the **total**
sea quadrature errors on the same mesh is $O(d)$,
irrespective of gap closings. In the centred level
comparison above, one may replace $Y_b$ by $X_b$ when
$J|s|\to0$, using the respective centres. The excitation
comparison follows as in [the original level proof](LIMITS.md#finite-size-spectra)
by tracking signs and carrying the mesh parity across
the bounded number of low levels.

Here is an algebraic proof of the variation statements.
Use $x=\tan(k/2)$ on the cut circle. A bounded real
function continuous outside at most $D$ points and
satisfying a nontrivial polynomial equation in $x$ and
its value of degree at most $D$ has variation at most
$C_D$ times its supremum norm. Indeed outside finitely
many exceptional heights each level is taken at most
$D$ times on the continuous pieces, by specializing the
polynomial. For any partition integrate the number of
times a horizontal level lies strictly between consecutive
values. Each such crossing on a continuous piece needs
a separate solution except at the finitely many endpoint
heights. Pay the jumps and exceptional point values
directly.

For eigenvalue sums, take all exterior-power **generators**
of the symbol, acting by summing its action on the factors
of each exterior power, including degree zero. On their
direct sum the spectrum contains every subset sum with
multiplicities. Taking the difference on the tensor product
of the two such spaces produces a rational matrix of
bounded degree whose characteristic polynomial gives the
required equation. The negative sums are continuous and
their difference has supremum $O(d)$ by the eigenvalue
bound.

For a projection entry first take the monic square-free
part of the characteristic polynomial over the field of
rational functions of $x$. This uses the Euclidean
algorithm with the spectral-variable derivative. The
number and degrees of the rational operations are bounded
in terms of the original size and degree. Outside the
finitely many poles, leading-coefficient failures and
zeros of the resulting discriminant, its roots
$\lambda_i$ are the distinct eigenvalues. There are
only boundedly many excluded points. The corresponding
projections are
$$
        \Pi_i=\prod_{j\ne i}(h-\lambda_j I)/(\lambda_i-\lambda_j).
$$
Any fixed entry of the negative projection is an entry
of a subset sum of these matrices. Take the product of
the linear factors for all these possible values of the
entry, using real and imaginary parts separately. The
coefficients are symmetric rational functions in the
roots with denominators cleared by a bounded power of
the discriminant. Reduction of the symmetric polynomials
to elementary ones gives rational coefficients of
uniformly bounded degree. Outside the excluded points
and the finitely many zeros of nonconstant eigenvalue
branches the negative projection is continuous. An
identically zero eigenvalue can simply be omitted, as
seen by removing the spectral-variable factor before
testing the constant term. This proves the variation
bound, since the entry size is at most one. On any
intervals of smoothness the same argument gives a
variation bound for the first derivative by its
supremum there: differentiate the rational expressions
using the implicit derivative of each simple root.
The number of intervals in this last statement is
assumed bounded.
