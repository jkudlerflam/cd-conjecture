# Positive vacancy kinetic energy around a defect

## Claim

**[proved]** For the literal vacancy lift of any fixed finite
$d_{\rm mat}$ Hermitian nearest-neighbor material bond $h$, set
the vacancy hopping to one, the occupied-pair interaction to $s h$
and the occupied-number chemical potential to zero. The physical
ring is one-site translation invariant with $d_{\rm mat}+1$ states
per site. Use the labelled charge cover of
[INTERVAL](../tagged_vacancy_20261218/INTERVAL.md), leaving the
full internal Hilbert space available. Choose an **absolute**
cover ground state with definite particle number $N$,
minimizing also over $N$. For $s\downarrow0$, $L\ge s^{-1}$, and
$R=\lceil s^{-1/2}\rceil$, the free particle and hole kinetic
excess in *every* window of $R$ consecutive material labels
obeys
$$
       \frac1R\sum_{j\in I} X_j=o(s).
$$
The $X_j\ge0$ are squares of the two physical square-root hopping
profiles with the rank of the cut recorded after the field acts.
[ENERGY](ENERGY.md) gives the exact definition, the proof of the
bound and the comparison of their sum with the hopping energy
above the negative-energy sea. The same window statement holds
on every fixed positive multiple of $R$. In physical units $s=J/t$
the bound is $o(J)$ **per label**. No rate is asserted.

**[proved]** A second result, [AVERAGE](AVERAGE.md), holds already
at prescribed particle number at any interior density. For arbitrary
bounded contact matrices in the Hamiltonian and arbitrary matrices
$\|b_j\|\le1$ on the internal space,
$$
 |I|^{-1}\left\|\sum_{j\in I}
      (A_j-\alpha)b_j\Psi\right\|=o(1),\qquad
 \alpha=\rho-\sin^2(\pi\rho)/(\pi^2\rho),
$$
uniformly on growing intervals as $s\to0$ and $L\to\infty$.
Here $\rho=N/L$, $\Psi$ is a cover ground vector and
$A_j$ is the projector to zero gap following particle $j$.
A prefix version is proved there too.

## Status and limitations

The quantitative energy argument uses number-changing comparisons
in the labelled system and requires unrestricted minimization.
It is not asserted at fixed $N$, within a single material sector,
or for the physical cyclic quotient alone. The quotient energy
comparison of INTERVAL by itself does not transfer a local
statement about a minimizing vector. These are microscopic energy
and fluctuation estimates. They give neither a Virasoro nor an
effective central charge.

The window result is relevant to [issue 1](https://github.com/jkudlerflam/cd-conjecture/issues/1).
An open-chain estimate with a bounded cutting cost would allow
$O(1/R)$ per label, larger than the scale of the interaction.
The new positive estimate is smaller than that scale even when
the interval is selected after seeing the material state. It
does not yet give a two-ended change of material coordinates with
$o(J)$ total cost, as needed for defects translating the pattern
on a long arc.

## Argument and checks

1. The contact process seen from a particle in the free sea has no
   nonconstant eigenfunctions under advancement by one particle.
   A putative eigenfunction would produce a bounded phase coboundary
   of the physical occupation count. Counting strings decay even
   with cylinder insertions at both ends, by the logarithmically
   divergent number variance. This gives the matrix-weighted
   cancellation from the [tagged theorem](../tagged_vacancy_20261218/).
2. [PACKETS](PACKETS.md) inserts a particle or a hole in a physical
   wave packet, putting the internal label change at a **fixed**
   rank. Its position relative to the packet produces a sum of
   successive material differences. Their means telescope, and
   the centered part is small by the first step. A cut-rank taper
   of width proportional to the inverse shell energy absorbs its
   own commutator in a semigroup estimate.
3. The particle and hole packet norm on a shell $\delta$ is
   $O(s/\delta^2)$ above the transition, up to a finite-size tail,
   and $o(1)$ on $\delta\asymp\sqrt{s}$. A dyadic summation with
   the correct spectral weights proves [the stated bound](ENERGY.md).

Author and AI assistance — Codex (GPT-6), 2026-12-18. The analytic
argument and finite algebra checks are by the same model. No independent
or human review is claimed.

## Reproducing

Run `python3 contrib/vacancy_excess_20261218/check.py` with NumPy.
This takes about a second. It compares local ordered-chart bilinears
against the cyclic Fourier decomposition with complex packets on four
small rings (14 characters). The largest deviation in the summed forms
was below $3\,10^{-14}$. It also checks 180 counting-string determinant
bounds including modified endpoints. These tests address the twist
sign and determinant identity. They do not measure an asymptotic
little-oh estimate.
