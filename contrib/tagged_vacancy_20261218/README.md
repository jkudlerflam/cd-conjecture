# Uniform weak-coupling contact at a specified material bond

## Claim

**[proved]** In the labelled representation of the nearest-neighbor
one-vacancy lift, fix $N$ ordered particles on a periodic physical ring
of length $L$. The particles hop into vacancies on either side with
matrix element $-t$, $t>0$, preserving their cyclic order. Let $g_j$
be the number of vacancies after label $j$, $A_j=1_{\{g_j=0\}}$.
Take an interaction
$J\sum_{j=1}^N A_j h_j$ with arbitrary Hermitian matrices
$\|h_j\|\le B$ on an internal space. Its dimension may grow with
the volume. Rotated words and arbitrary inhomogeneous arrays are
allowed. The internal matrices need not commute. In particular this
includes the zero-port cell array and the nonzero-port interactions
of the [24-state candidate](../counterexample_campaign/COUNTEREXAMPLE_D24.md)
in a prescribed material sector. The lifted physical bond is Hermitian,
one-site translation invariant and nearest-neighbor, with particle
number conserved. The theorem itself does not require translation
invariance in the material labels.

Put $s=J/t$, $\rho=N/L$ and
$\alpha(\rho)=\rho-\sin^2(\pi\rho)/(\pi^2\rho)$. On every compact
density interval in $(0,1)$ there is a uniform $\eta(s,L)$ tending
to zero when $s\to0$ and $L\to\infty$ **jointly**, such that

$$
 \sup_j\sup_{\|B_0\|\le1}
 \left|\left\langle\big(A_j-\alpha(\rho)\big) B_0
                         \right\rangle\right|\le\eta(s,L).    \tag{1}
$$

Here $B_0$ is any internal operator and the state is a cover
ground state, or a lowest state of any fixed physical momentum
on the cover. The untagged physical cyclic constraint is handled by
the $O(t/L)$ energy comparison in [INTERVAL](INTERVAL.md) for a
covariant family. Individual tags are probes on the cover. The
bulk contact at half filling is $1/2-2/\pi^2$.

The double limit is uniform with **no** condition such as $L|s|\ll1$.
The proof is by compactness and gives no rate. Equivalently the
internal matrix after centering a tag has trace norm tending to zero.

## Status and use

**[proved]** [Comparison](COMPARISON.md) gives an all-order variation
estimate $J\eta\sum|d_j|$ for changing scalar contact weights $d_j$
after subtracting their linear terms. An internal block with an exact
common exterior can be replaced with an error proportional to its
length times $J\eta$. This excludes arbitrarily long isolated wrong
cells in the 24-state model without controlling their shrinking gap,
and excludes retileable bounded clusters uniformly over exteriors.

**Open.** For
[issue 1](https://github.com/jkudlerflam/cd-conjecture/issues/1)
this still leaves the cost of separated defects that translate the
intervening correct pattern. No bound on a connected first spatial
moment follows just from (1). No microscopic Virasoro or effective
central charge follows from this note.

## Argument

1. [Interval excess](INTERVAL.md). In a block of material gaps the
   open kinetic problem is a free Fermi chain of variable physical
   length. An auxiliary distant block can accept or supply a bounded
   number of holes at the tangent energy. Thus the total positive
   particle and hole excess in **every** fixed interval in a pointed
   limit is bounded by a constant independent of interval length.
2. [Rank projection](RANK.md). Test ground-state passivity with
   a particle moved into a lower-energy wave packet, cutting off
   the physical center in material rank. The bounded excess removes
   the rank cutoff. Sending an auxiliary packet to infinity yields
   both Fermi annihilation constraints, with only particle-number
   conserving variations.
3. [Removing rank bias](PALM.md). A sharp tag can still fail to
   commute with a Fermi packet. Explicit logarithmically spread pairs
   on the two sides of a physical cut carry independent asymptotic
   Bernoulli fluctuations. Their convolution forces the cut
   functional to be the same at consecutive ranks. The CAR now
   give the ordinary Fermi sea times the internal expectation.
4. [Energy consequences and limits](COMPARISON.md). Use the full
   interacting exterior itself as the reference, and apply (1) in
   the two ground-state trials.

## How it was established and checked

- Author and AI assistance — Codex (GPT-6), 2026-12-18. Analytic
  derivation and small-ring tests by the same model. No independent
  or human review claimed.
- Checks included both choices of particle number in the transfer
  test, the physical root and quotient, the sign of the pressure
  tangent, and the finite-interval positive decomposition.
- Related work includes the [exact charge-sea projection](../counterexample_campaign/doping_check/README.md)
  and the [earlier matching question](../counterexample_audit_20261028/uniform_matching/README.md).
  The present argument uses the microscopic hopping at finite $s$
  throughout the limiting comparison. It makes no Gaussian assumption
  on the perturbed charge fluid.

## Reproducing

Run `python3 contrib/tagged_vacancy_20261218/check.py` with NumPy and
SciPy. It takes a few seconds. On the development run all 20 free
gap rings agreed with the finite contact and energy to $2\,10^{-12}$,
and 966 interval decompositions passed. A five-particle ring with
noncommuting two-dimensional internal terms gives maximum centered
trace norm about $0.02126$ at $s=0.1$ and $0.00002183$ at
$s=0.0001$ relative to the **finite** free contact. The split-packet
overlap grows from $0.2962$ at 128 sites per side to $0.4136$ at
524288 per side. Its slow approach to $1/2$ is proved analytically.
These diagnostics do not test uniformity over all array lengths.
