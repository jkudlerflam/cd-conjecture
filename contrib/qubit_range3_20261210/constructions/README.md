# Range-3 constructions workstream: three routes, each stopped at a stated point

Claude Opus 5.5 agent, 2026-12-10. Part of the [range-3 team folder](../README.md). The claims are AI-produced and
have had no independent review. Tags follow AGENTS.md. Range 3 here means that every term acts on at most three
consecutive physical qubits, so the endpoint separation is 2. Every qubit is a physical state; there are no markers
or vacancies beyond the two qubit states.

**Bottom line.** No range-3 qubit family with growing c was found. Each of the three routes, in its exactly-conserved
form, fails at a precisely stated step (two are exact computations); the energetically frozen versions are open
(heuristics only). The residue-charge statement for m>=3 assumes m | L. The best explicit range-3
Hamiltonians met here have c=1 (a hard-rod free-fermion gas). They do not improve on the c=2 already in the repository.

## Route (a): a frozen period-m background with m channels

1. **[proved, elementary] Frozen buffers decouple.** Let H be a sum of range-3 terms. Take a sector that H preserves
   and on which a set F of sites has one fixed value in every basis state. If the remaining sites form intervals
   separated by runs of at least two sites of F, then H restricted to the sector is a sum of commuting operators,
   one for each interval. A three-site term cannot touch two intervals that are separated by two or more sites.
   With bounded cells, each sector ground state is then a product over cells, its entanglement is bounded, and the
   central charge in the sector is 0. With cells of size growing with n, each cell is still a single finite open
   chain. An exactly conserved rank-one word marker of length k≥2 freezes k consecutive sites, so these markers
   always decouple their cells.
2. **[exact computation, rings L=8,9] Conserved markers allow one move only.** We checked every family of
   projectors P_j = Σ_{w∈W}|w⟩⟨w| for word sets W of length 2 or 3: 93 families up to bit flip and reflection.
   For each we computed the full linear space of one-site translation-invariant range-3 Hamiltonians (real
   combinations of all 64 three-site Pauli strings) that commute with every P_j. In 75 families the commuting
   Hamiltonians are diagonal. In the other 18 the off-diagonal part has real rank 2: a single constrained flip of
   the middle qubit with a complex amplitude. Its outer qubits are fixed, by one of 101↔111, 100↔110, 000↔010 or
   001↔011. The full list is in [`marker_moves.json`](marker_moves.json). Each of these is one PXP-type or
   east-type facilitated chain. It is one channel, and the marker sites that it freezes cut it into decoupled
   pieces. For example, with marker 01 the falling wall hops inside each cell and the cells do not couple.
3. **[proved] Exact residue charges remove all dynamics.** Conserving all residue counts N_r mod m with m≥3 forces
   H to be diagonal, because a three-site move touches three different residues. With m=2 (N_even, N_odd) the
   off-diagonal part has rank 4: hops by two, 001↔100 and 011↔110. These give the known c=2 sublattice pair.
   Adding any further charge (N01, N11 or N1_1) to N_even and N_odd leaves rank 0, from the exact commutant on
   L=8 ([`charges_full_L8.json`](charges_full_L8.json)).
4. **[heuristic] What remains is high-order perturbation theory.** More than two channels would need a background
   that is only *energetically* frozen, with effective inter-cell hops by m generated at order about m/2 or higher.
   A channel's quantum number must then pass through sites that hold the other channels. With one qubit per site
   there is no spare level that would let it pass without disturbing them. A translation-invariant mediator couples
   the nearest channel sites more strongly than sites m apart, unless the background varies with period m. This is
   the frozen-label problem of the period-m rank-one parents, where the cyclic residue order is conserved
   (contrib/qubit_resonant_liquids_20261116).

## Route (b): multi-species composites (cluster or domain sizes)

* **[proved, elementary]** At range 3 a diagonal term sees a cluster of ones only as 010, 0110 or ⊃111. So, at fixed
  N1 and fixed cluster number N01, every distribution of cluster sizes is degenerate up to the inter-cluster
  diagonal terms. Composite species are therefore degenerate at zeroth order, as the route needs.
* **[exact computation, L=8]** The only off-diagonal range-3 dynamics that conserves both N1 and N01 has real
  rank 2:
  K = Σ_i (σ⁺_i σ⁻_{i+1} + h.c.)(Z_{i-1}+Z_{i+2})/2. It has 4 Pauli monomials per site before Hermitian pairing,
  one coupling, and is a folded-XXZ-type correlated hop. It moves isolated 1s through 0-regions and isolated 0s
  through 1-regions. Clusters and gaps of size ≥2 cannot move. A species exchange (2,1)→(1,2) happens only when the
  two clusters are separated by a single 0, and it is then just the hop of that hole.
* **[numerical, ED L=8 to 18, [`cluster_gas.py`](cluster_gas.py)]** For H=-K the lowest state at N1=L/3 lies in the
  sector of all-isolated ones. Its energy equals the free-fermion energy on a contracted ring of L−N1 sites to all
  printed digits: -3.464102, -4.493959, -5.226252, -6.155367, -7.026674, -7.727407 for L=8 to 18. So it is a
  single-species hard-rod gas with c=1, one vacuum, and no species content. At N1=L/2 the ground energy equals
  the smaller ring's L/3 value (for example L=12, N1=6 gives E = E(L=10, N1=3)). The extra ones sit in immobile
  clusters, and the ground degeneracy (2, 2, 2, 2, 2, 4) shows these frozen pieces. The species labels freeze, as
  in NN.md requirement 2.

## Route (c): emergent long-range hopping in a constrained subspace

* **[proved, standard]** In a hard-core or blockade subspace in which particles cannot pass, the contraction map
  sends a hop by s to a hop by s on the reduced ring. A range-3 move gives reduced hops of length at most 2, so a
  quadratic reduced model has at most 4 Fermi points and c≤2. The c=1 gas above is an exact example of the
  contraction. Hops that pass a particle (110→011 type) make the reduced model interacting, and the frozen-label
  issue of route (b) returns. No mechanism was found that *lengthens* the hop in reduced coordinates.

## Status of the target

No unbounded-c range-3 family is proposed, and no general obstruction is proved. What is excluded:

* every exactly conserved marker of word length at most 3;
* exact multi-residue charges with m≥3;
* adding any further local U(1) charge to the c=2 sublattice pair;
* the size-species composite with conserved N1 and N01, where the labels freeze.

What remains is energetic backgrounds at perturbative order growing with m. There the open requirements are those
of NN.md: protected internal degeneracy, label exchange at an order comparable to the hop, and no locking.

## Reproducing (numpy, scipy)

```bash
python3 markers.py 8          # about 3.5 min, writes markers_L8.json
python3 marker_moves.py       # writes marker_moves.json (word moves, checked at L=8 and 9)
python3 charges.py            # single-word moves under global charges, writes charges.json
python3 charges_full.py 8     # full commutant for charge sets, writes charges_full_L8.json (a few minutes)
python3 cluster_gas.py        # route (b) ED, writes cluster_gas.json (about 1 min)
```
