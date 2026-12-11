# micro_d8: direct DMRG on the literal eight-state bond

2026-12-11. Sal Pace (salpace), with Claude Opus 5.5 doing the computation. This is a working note of the c-numerics
team ([plan](../README.md)). The adversarial pass is recorded in [ATTACK.md](../adversary/ATTACK.md).

**Bottom line, after the adversarial pass ([ATTACK.md](../adversary/ATTACK.md)).** The literal bond is implemented
and checked against bond.py (to 3.6·10⁻¹³) with an exact wall-sector restriction. **No statement about c is made at
any control point, nor about the theorem's regime.** An earlier draft said "c = 0 at n = 2 and n = 3" because the
lowest 8-cell states found were product band insulators. The adversary broke that: at the band-favourable points C2
(λ=0.01, U=2000) and C3 (λ=10⁻³, U=2·10⁴), two-cell ED shows inter-cell hopping 1.5× and 1.9× the predicted λ²g²T and
an intra-cell orbital splitting about 400× smaller than the hopping, so the predicted Fermi-sea gain (2.4·10⁻⁸ at N = 8)
exceeds by over 100× the 1.7·10⁻¹⁰ by which our DMRG preferred the product state, and that DMRG energy was still moving
with χ. Read the product states as a DMRG/seeding failure. What survives:
* [numerical] At U = 20 a Q-mediated intra-cell orbital potential ≈ 0.9 λg²/U² (adversary's own ED) is a genuine
  feature of the bond, not cancelled by its field, wall μ or termination terms. It dominates the inter-cell hopping
  there. Every relaxed point we used violates the derivation's own condition Uλg² ≫ 1, so none probes the theorem.
* [numerical] For n = 3 the slowest logical scale at relaxed controls (~10⁻¹⁵–10⁻¹⁷ absolute) is below double-precision
  roundoff, so double-precision DMRG of the literal bond cannot resolve F = 3.
* [exact] A free logical band with F = 2 or 3 cannot be told apart by a c fit below about 64 cells (320–390 sites);
  only an equal-size comparison with the free band is meaningful.
Open next step: a sign-checked multi-fermion seed and higher χ at C2/C3.

## 1. Model and verification [numerical, exact checks]

* `micro_model.py` builds the bond of `../../d8_wall_band_20261204/bond.py` (`rules`, on-site energies,
  termination, wall μ) as a tenpy `MPOModel` on the open chain `P[n+2]P[n+2]…P`.
  It has N cells, N+1 walls and N(n+3)+1 sites. Wall sites carry {P,Q} (dim 2) and bulk sites carry {0,1,A,B,X_A,X_B}
  (dim 6). The charge Q of bond.py (0,2,−1,1,−1,1,0,1) is conserved. On-site energies are applied once per site;
  bond.py splits them over the two bonds, which differs only at the two end walls.
  The chiral exchange was not included, because the real family already certifies n = 2 and n = 3.
* The restriction is exact. `check_restriction_exact()` asserts that no rule moves a site between the wall and bulk letters,
  and that the numerical 64×64 bond has no matrix element between pair types.
* `verify_model.py` checks the MPO against bond.py. It compares ⟨ψ|H|ψ⟩ on random complex product states with a dense
  application of bond.py's restricted 64×64 bonds, for (n,N) = (1,1),(2,1),(1,2),(2,2) and generic couplings.
  The maximum deviation is 3.6·10⁻¹³ (runtime 20 s).
* `ed_two_cells.py` builds a charge-resolved sparse Hamiltonian directly from bond.py. For two cells at n = 2 it has
  1.32·10⁶ states at Q = 2. It extracts the des Cloizeaux effective Hamiltonian on the 2n one-fermion code states.

## 2. Controls: what can and cannot be relaxed

The leading band is H_eff = λ²g² Σ_j c_j† T c_{j+1} + h.c. (`band.py` is a float version of check_finite.py). In
units of λ²g² (`control_table.py`, `runs/control_table.txt`):

| carrier controls | head gap | F | max\|H(k)\| | v_min | singular values of T |
|---|---:|---:|---:|---:|---|
| theorem n=2 (a=4, D=4096, w=1/8) | 3.80 | 2 | 4.8e-35 | 2.7e-41 | 2.4e-35, 9.3e-42 |
| theorem n=3 | 3.78 | 3 | 2.8e-42 | 7.1e-55 | 1.4e-42 … 2.1e-55 |
| a=4, D=0, n=2 | 2.27 | **0** | 2.2e-12 | – | |
| a=4, D=0, n=3 | 2.20 | **1** | 5.5e-14 | 1.3e-25 | |
| **relaxed C, n=2** (a=0.75, D=2, w=0.3) | 0.10 | 2 | 1.0e-2 | 3.9e-5 | 5.0e-3, 1.5e-5 |
| **relaxed C, n=3** (a=1, D=2, w=0.45, term=1) | 0.18 | 3 | 1.5e-5 | 2.8e-9 | 7.8e-6, 1.6e-7, 1.9e-9 |

A scan over a ∈ [0.5,4], D ∈ [0,256], w ∈ [0.05,1.5] and termination ∈ {0,1} (`scan_controls.py`) gives the following.
A small D destroys the count (n=2 becomes gapped, n=3 gives F=1) unless the head gap is made small. With a head gap
of 0.5 or more, the best band is about 1e-9 (n=2) and 1e-12 (n=3) in units of λ²g². **The slowest velocity relative
to the bandwidth is at best about 4e-3 (n=2) and 2e-4 (n=3).** This is the (w/2a)^{4i} hierarchy of DERIVATION.md,
and no choice of carrier parameters removes it.

The remaining couplings are constrained as follows.
* **g (conversion).** g must be much smaller than the head gap. At g = 0.3 the heads condense: with C carriers, an
  N = 4 DMRG has 4 heads, and the one-cell head-pair margin turns negative. One-cell ED (`one_cell_scan.py`) gives a
  head-pair margin of +0.08 at g = 0.1, against −0.10 binding at g = 0.3. We use g = 0.1.
* **U (wall gap).** A single-wall, Q-assisted process (P0→QA, two conversions, return) gives an **intra-cell orbital
  potential** of about −2.25 λ²g² (20/U)² (10⁻³/λ), which scales as λg²/U² (`onecell_potential.py`,
  `runs/onecell_potential.txt`). The theorem bounds it by O(λ/U), and on its schedule it is t³⁵. At U = 20 and λ = 10⁻³
  it is about 250 times the leading inter-cell hopping. It falls below the slow singular value only when
  U² ≫ 1/(λ|T_slow|).
* **λ (wall flip).** λ is limited by λ ≪ head gap, and by λ/g² ≪ 1 for the endpoint corrections. At n=1 the two-cell
  effective hopping approaches T as λ,g → 0: it is 0.0228 against the predicted 0.02283 at λ=10⁻³, g=0.03.

The map to the theorem schedule (g=t, λ=t⁵, U=t⁻³⁰, a=4, w=1/8, D=4096) is as follows. Our g=0.1 corresponds to t=0.1,
which would give λ=10⁻⁵ and U=10³⁰. We use λ=10⁻³…10⁻², which is far larger relative to g, and U=20…2000.
We also replace a, D and w by a=0.75, D=2 and w=0.3 so that the band is above the double-precision floor at all.
None of our points lies on the theorem's schedule.

**Precision budget.** At λ=0.01, g=0.1 and the n=2 C carrier, λ²g² = 10⁻⁶. The fast hopping is about 5e-9, the slow
singular value about 2e-11, and the slow mode's level spacing at N=8 about 1e-11. A Hamiltonian with U = 2000 carries
roundoff of about 1e-13 per local solve. The fast Fermi pair is resolvable at n=2, and the slow one is marginal.
At n=3 the slowest scale is about 2e-15 and lies below roundoff. **n=3 at F=3 cannot be resolved by any
double-precision microscopic method at relaxed controls of this family.**

## 3. Two-cell ED of the band [numerical]

These are inter-cell singular values of the effective code Hamiltonian, divided by λ²g², against T (n=2, C carrier):

| λ, g, U | micro | T |
|---|---|---|
| 0.03, 0.1, 20 | 5.14e-3, 9.8e-6 | 5.00e-3, 1.48e-5 |
| 0.001, 0.1, 20 | 9.3e-3, 1.9e-5 | 5.00e-3, 1.48e-5 |

The leading direction is reproduced, with the expected O(g², λ/g²) shifts. The intra-cell diagonal at
(0.001, 0.1, 20) is −1.12 and +1.14 for orbitals 0 and 1 in *both* cells, against an inter-cell hopping of at most 0.009.
That is the Q-assisted potential above. With it the logical model is a band insulator with orbital 0 filled.

## 4. DMRG on open chains [numerical]

`run_dmrg.py` starts from a product code state. `seeded_dmrg.py` starts from the free logical Fermi sea of T, obtained by
DMRG on the free chain and embedded with walls P and endpoint zeros. Both use two-site DMRG with the mixer and charge
conserved at half filling (n_f = nN/2). Entropies are read at the bond left of each interior wall. `analyze.py`
prints the summary into `summary.json`.

| run | n, N | λ, g, U | E | S at cell cuts | free band S_mid (same N) |
|---|---|---|---|---|---|
| product | 2, 8 | 0.03, 0.1, 20 | 0.0945516015 | 0.0113 (flat) | 1.788 |
| product | 2, 8 | 0.001, 0.1, 20 | 0.0032377120585 | 0.0004 (flat), orbital 0 filled in every cell | 1.788 |
| seeded | 2, 8 | 0.001, 0.1, 20 | 0.0032377893338 (**higher by 7.7e-11**) | ≈1.0 | 1.788 |
| product | 3, 8 | 0.001, 0.1, 20 (n=3 C carrier) | 0.0034053757 | 0.0004 (flat) | 1.980 |
| product, orbital 0 | 2, 8 | 0.01, 0.1, 2000 (C2) | 0.0196575980 | 0.0004 (flat) | 1.788 |
| product, orbital 1 | 2, 8 | C2 | 0.0196580082 (+4.1e-10) | 0.0004 | 1.788 |
| seeded χ=48 / 96 | 2, 8 | C2 | 0.0196578679 / 0.0196577688 (+1.7e-10) | 0.55–1.06 (S_mid 1.035) | 1.788 |
| product, orbital 0 | 2, 8 | 0.001, 0.1, 2·10⁴ (C3) | 0.0019965378 | ≈0 (S_max 0.23 inside a cell) | 1.788 |
| product, orbital 1 | 2, 8 | C3 | 0.0019965388 (+1.0e-9) | ≈0 | 1.788 |
| seeded | 2, 8 | C3 | 0.0019965410 (+3.2e-9) | 0–1.08 (S_mid 0.98) | 1.788 |

The predicted gain of the Fermi sea over a product code state is Σ_{ε<0} ε = −0.024 λ²g² at N = 8 (the bare T of the
C carrier). That is −2.4·10⁻⁸ at C2 and −2.4·10⁻¹⁰ at C3. At C2 the observed sign is reversed, while the energy
differences from other sources (pattern, χ, seeding) are only ~10⁻¹⁰, two orders smaller than the predicted gain.
So the microscopic inter-cell kinetic energy is far weaker than λ²g²T predicts on the multi-cell chain, or it is
cancelled. At C3 every difference (1–3·10⁻⁹) exceeds the predicted band energy, so the band is not the leading
non-scalar term there. **Caveat:** the seeded state embeds the free Fermi sea with tenpy's Jordan–Wigner order. The
one-fermion signs were checked against two-cell ED, but the multi-fermion JW convention was not independently checked.
A wrong convention would make the seeded state a poor variational state, so the seeded-versus-product comparison
is suggestive rather than conclusive.

At U = 20 the seeded Fermi-sea state is variationally beaten by the product band insulator, consistent with the
ED-measured intra-cell potential. Plain DMRG from product states cannot move fermions between cells anyway: the
inter-cell hopping is a fourth-order, multi-site process of about 1e-11. Product-seeded runs alone are therefore not
evidence, and we always compare energies with the seeded run.

**Free-band finite-size reference [numerical, exact].** This is the free open-chain entropy at half filling with
Calabrese–Cardy fits over cell cuts (`free_reference.py`, `free_reference.json`):

| n | N=8 S_mid | N=16 | N=32 | c_CC(N=32) | c_CC(N=128) | doubling 64→128 |
|---|---:|---:|---:|---:|---:|---:|
| 2 (F=2) | 1.788 | 2.156 | 2.421 | 2.55 | 1.98 | 2.09 |
| 3 (F=3) | 1.980 | 2.350 | 2.827 | 3.91 | 3.01 | 3.13 |

Even the exact free band gives c_CC between −8 and 4.8 below N ≈ 32 cells. The slow orbitals are nearly decoupled, and
the band reads its F only for N ≳ 64 cells, which is 320–390 sites. The same fit on a uniform c=1 tight-binding chain
gives 1.24 (N=16), 1.04 (N=32) and 0.99 (N=64). So even a perfect microscopic DMRG at 8–32 cells could not distinguish
F = 2 from 3 by a c fit. Only a direct comparison of S with the free band at equal N is meaningful.

## 5. Status

* [numerical] The tenpy model equals bond.py and the wall-sector restriction is exact.
* [numerical] At relaxed controls the leading inter-cell coefficient of the band is reproduced microscopically (n=2, two cells).
* [numerical, withdrawn after adversarial pass] "The lowest 8-cell state is a product band insulator, c = 0." At U = 20
  the Q-assisted intra-cell potential ∝ λg²/U² does dominate; at C2/C3 the product states are a DMRG/seeding failure.
  No statement about c at any control point.
* [heuristic] A microscopic c = F_n test would need U² λ |T_slow| ≫ 1 together with the slow scale above roundoff.
  For n ≥ 3 we found no such window in this family (section 2).
* Not established: c growth from n=2 to n=3. Velocities and charge gaps were not measured, because the ground state
  is not in the intended phase.

## Reproduction

Run these from this folder with OMP_NUM_THREADS=1. Runtimes are on a contended 4-core machine.

~~~sh
python3 verify_model.py                     # 20 s
python3 control_table.py                    # 10 s
python3 free_reference.py                   # 60 s
python3 onecell_potential.py                # 2 min
python3 ed_two_cells.py '{"n":2,"a":0.75,"D":2.0,"w":0.3,"g":0.1,"lam":0.03,"U":20.0}'   # 6-14 min, 1.3M states
python3 md8_launch.py product '{"n":2,"N":8,"a":0.75,"D":2.0,"w":0.3,"g":0.1,"lam":0.001,"U":20.0,"chis":[64],"sweeps":16}' runs/x.json   # ~6 min
python3 md8_launch.py seeded  '{...same...}' runs/y.json   # ~4 min
python3 analyze.py
~~~
