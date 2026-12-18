# Frozen quartics and velocities with a real running cutoff

## Claim

For the source-free, zero-temperature **plane reference theory** of
[Porta–Scola–Singh (PSS), §5](https://arxiv.org/pdf/2509.08665v1#page=63),
the **actual-flow** bounds of their Proposition 5.3 suffice to give
a **frozen-history** bound in their real running-velocity convention.
This is a way to supply the extra step in
[issue 5](https://github.com/jkudlerflam/cd-conjecture/issues/5).

Take finitely many separately conserved complex branches with linear
dispersion, real nonzero signed velocities in a fixed compact subset of
the open nonzero-velocity domain, and a real local marginal coupling for
each unordered pair of distinct densities. Use the smooth dyadically
nested cutoff, derivative convention, reflection symmetries and
irrelevant norm of [SHELL](SHELL.md). Start in the infrared with
quartics and remaining data of size $O(t)$, the part with six or
more fields of size $O(t^2)$. For all sufficiently small $t$ one has,
at distance $j\ge0$ from that initial scale,

$$
            |\beta^g_j|\le Ct^2 2^{-\theta j},\qquad
            |\beta^v_j|\le Ct 2^{-\theta j}
$$

for some $\theta>0$, in each of the following recursions.

* Hold the quartics and velocities constant, iterating the derivatives
  and irrelevant data.
* Hold the quartics constant and update the velocities as well.
* Update all coordinates from the indicated small initial data.

In the first case the shell uses the current normalized derivative
increment for its inner cutoff and the same prescribed velocity again
on entering the next shell. See equations (1)–(2) of SHELL.
The proof gives real history marks too. No continuation of a smooth
cutoff to complex velocities is assumed. The constants need not be
uniform in the number of branches or as velocities approach zero.

This result concerns the reference contribution to a renormalization
group recursion. It makes no assertion of a microscopic Virasoro
central charge, of an effective central charge, or of uniform
finite-temperature, source, vacuum or lattice bounds.

## Status

**[proved]** The implication, using the stated actual-flow input, is
proved in [TRANSFER](TRANSFER.md) and [SHELL](SHELL.md). The paper's
actual-flow estimate is a **[read]** input. The Ward-identity analysis
behind it is not reproved here. [BRIDGE](BRIDGE.md) gives a separate
**[proved]** implication from fixed-metric actual trajectories, under
the explicit initial-norm and trajectory hypotheses there. It isolates
the change of scheme if one wants to use the earlier reference theory
directly. Independent review of the infinite-dimensional estimates
and of the convention match would be valuable.

## How it was established and checked

- Author and AI assistance — Codex (GPT-6), derivation, primary-source
  comparison and exact finite-algebra test, 2026-12-18.
- Checks by the same model — the first-order and stationary maps,
  contractions within one vertex, support restrictions, and the
  two-step composition below. No independent or human check claimed.

## What the papers supply

**[read]** [Mastropietro–Porta (MP), (8.59)–(8.61), Theorem 8.5](https://arxiv.org/pdf/2108.13708#page=47)
write the beta functions as functions of the *quartic* history.
In [§9.4.3, (9.104)–(9.109)](https://arxiv.org/pdf/2108.13708#page=65)
one finds the actual trajectory bounds (9.105), (9.108) and then the
constant-quartic estimates (9.107), (9.109). The metric in (7.6)–(7.9)
uses the bare velocities. The denominator changes as in (8.35)–(8.37)
and the single shell in (8.48)–(8.50) uses a difference of those
cutoffs. Time reflection interchanges the two conventions for the
sign of $ik_0$. These formulas do not state a constant history of
independently prescribed velocities and quartics for the moving cutoff.

**[read]** [PSS §5.4, just before Proposition 5.3](https://arxiv.org/pdf/2509.08665v1#page=67)
specifies the same negative-scale prescription as §4, with Definition
4.2 for localization. Proposition 5.3, (5.34), states actual
quartic deviations $O(t^2)$ and velocity deviations $O(t)$,
uniform in the lower scale and regulators. Remark 5.4 discusses
zero temperature. The reference propagator (5.11) is linear in the
denominator after removal of the auxiliary regulators. For the shell
identification use (4.59), (4.67), (4.75), (4.77)–(4.80) and
(4.85)–(4.88), as detailed in SHELL. We use **only** the actual
bounds of (5.34). Inferring a frozen bound from them requires an
argument. In particular, the citation to MP next to (5.34) does not
serve here as a proof of that inference.

## Applying the criterion

Choose $Z=1$, arbitrary fixed nonzero bare velocities, a fixed finite
upper cutoff $N>0$, and a real potential with Fourier transform
smooth, compactly supported, even separately in both arguments, and
equal to one at the origin. These choices obey PSS (5.4)–(5.19).
The independent real symmetric off-diagonal entries in (5.15) cover
every quartic direction. Use the coefficient of a single unordered
density product in the **exponent** as the coordinate in all maps.
The factor $1/2$ for the ordered sum of the potential cancels on
collecting the pair. An overall sign from using the potential instead
of the exponent, or an ordered-pair multiplicity in the running
vertex, is fixed once by its linear vertex. The same conversion is
made at every scale. Equivalently calibrate the bare direction by
the first-order vertex at the first infrared scale. A single quartic
vertex gives that same local vertex at every fixed scale to first
order. Its map from the independent bare entries is nonsingular.

Only a finite number of upper shells is needed here. With fixed $N$
their joint covariance away from the infrared patch is smooth on a
compact annulus. The potential has all polynomial position moments.
For the connected expansion use the tree proof in SHELL directly
with degree-four inputs only. Each order $p$ has at most $4p$ fields,
so even an arbitrary fixed output field radius costs only a constant
to the power $p$. This gives $O(t)$ in the required norm, including
localization, and $O(t^2)$ in degrees at least six. Small changes to
the initial velocity and the first normalization are harmless. No
estimate uniform in the upper cutoff on this stronger norm is needed.

**Sign convention.** In the Gaussian convention of (5.13) with
$\langle\psi^-\psi^+\rangle=C$, a term $+\psi^+ A\psi^-$ in
the exponent changes $C^{-1}$ to $C^{-1}-A$. Thus our inverse
increment $L_z$ is the negative of that exponent coefficient.
We use the actual absorption identity (4.73) and define $z$ by
(4.75). If the plus coefficient in (4.71) is read literally in
that order with a plus exponent it would require the opposite
sign for the $z$ in (4.75). These printed signs should not both
be imposed as separate conventions. The theorem input here is
(5.34) for the genuine Gaussian integration. The proof makes
no claim for a recursion reversing the sign of the actual
self-energy update.

**Taking fixed prefixes to the plane.** Use the continuum propagator
(5.11) at fixed $N$, then take the spacetime periods to infinity
at each fixed finite infrared depth as in Remark 5.4. Here are
details of why this last step requires no exchange of an infinite
iteration with a thermodynamic limit.

* Realize words on the torus by extending fields antiperiodically
  to the plane, using the original relative displacements in each
  word. The common translation is integrated once on the torus.
  Initialize the density potential in this representation by its
  plane measure. For a connected integration, unfold just the
  tree lines to the plane. Each translate on a tree edge can be
  assigned uniquely by shifting all vertex translations in its
  descendant subtree. The signs cancel because every vertex has
  even degree including its external fields. Leave all other
  contractions as periodized covariances, with the corresponding
  signs on their translated endpoints.
* Thus the same tree bound holds in the lifted norm, with uniform
  Fourier-sum Gram constants for large periods. At fixed input
  shapes the interpolated remaining minors converge to the plane
  minors. Annular Fourier bounds dominate all unfolded lines in
  weighted absolute integral. Output displacements in this formula
  are the actual lifted ones, independent of the periods. Hence
  dominated convergence applies in weighted variation, first at
  fixed degrees and orders and then by the summable bounds of SHELL.
  Small changes in input measures are controlled by multilinearity.
* Apply the plane Taylor projection to these lifted words. To
  implement the exact finite-volume projection, correct its local
  coefficients by the difference of the two projections and carry
  the opposite local difference in the remainder. Such a correction
  is a finite collection of local words of degree at most four.
  It tends to zero at fixed depth. The evaluation on the finitely
  many near-zero frequencies is uniformly bounded on the lifted
  raw norm, and a first divided difference is bounded by
  $C(1+D)$ by the mean-value theorem. This includes any existing
  momentum polynomials on the two- and four-leg words. The evaluations
  tend to the Taylor data, also if both components are discretized
  at distance of order inverse period. For an uncontracted type 2
  word one may expand it just for this evaluation. These corrections
  can be carried as small ordinary local inputs at the next step,
  where the same connected bound applies. Their linear dilation
  need not contract for any fixed finite prefix.
* Induct on depth. The plane data stay in the small shell domain
  by (5.34) at preceding depths, contraction and quadratic forcing.
  For any one further step the lifted torus inputs therefore lie
  in the convergence ball with slack for sufficiently large periods.
  The preceding convergence and vanishing local corrections identify
  the next plane data and pass (5.34) to them. The initial finite
  upper integration follows by the same unfolding with quartic
  inputs. The size of the periods may depend on the prefix.
  The constants in the limiting marginal bounds do not.

Thus assumption 3 of [TRANSFER](TRANSFER.md) holds with the desired
directions. The main idea is to compare the stationary beta at the
running cutoff to the one obtained by keeping just its inner cutoff
metric fixed at the incoming velocity. The difference is bounded by
a small multiple of the stationary velocity beta itself. The latter
comparison problem is analytic in the quartics. Its first nonzero
Taylor coefficient would force sustained drift along an actual
trajectory. The contraction bounds show that the initial transient
cannot compensate for that drift. Hence there is no such coefficient
and the relative bound also removes any flat remainder.

## Reproducing

The principal result is analytic. For the optional bridge run

```sh
python3 contrib/frozen_reference_20261218/check_bridge.py
```

This uses the standard library and takes about one second. It checks
48 seven-mode compositions with exact rational arithmetic on the
commuting square-zero density subalgebra. The same 48 cases disagree
when the intermediate plateau is deliberately broken where the final
cutoff is positive and the kinetic coefficient changes. These are
checks of the normalization and support condition only.

## Relation to other work

This supplies the plane reference estimate sought in
[CONSTANT_HISTORY_COMPARISON](../direct_attack_20261028/vacancy/CONSTANT_HISTORY_COMPARISON.md)
and uses the independent-history convention of
[REAL_CUTOFF_MARKS](../direct_attack_20261028/infrared/REAL_CUTOFF_MARKS.md).
It leaves the comparison with a particular microscopic model, the
control of resonances and relevant terms, and any claim about the
finite-size partition function to separate arguments.
