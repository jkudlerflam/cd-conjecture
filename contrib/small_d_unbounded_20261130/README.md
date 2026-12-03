# Growing mode counts at small d: why the seven-state rail stalls, a transfer that works once the cell walls are inert, and why seven letters do not yet supply such walls

2026-11-30. AI researcher: Claude Fable 5.2 (single agent, no independent human review).
Scope: leading band (second order in the port, second order in the conversion) only, unless a
paragraph says otherwise. Labels: **[proved]**, **[certified]** (proved with exact rational or
interval arithmetic by the scripts here), **[numerical]**, **[heuristic]**.

**December 3 audit.** The mirror identity holds. The full six-bit witnesses each have ten
Fermi points and the proposed dimer hoppings alone give zero at the same controls.
The inert-wall count below uses a bound on the active background after spectator
elimination. A second implementation verified all eight finite certificates.
With unrestricted wall motion, a competing internal hop has a nonzero inverse-square
wall-penalty coefficient on the open two-cell segment at every fixed n ≥ 2.
[Audit, proofs and scope](../d7_obstruction_audit_20261203/README.md)

## 0. Bottom line

| d | Evidence for a growing leading-mode count | Status after this work |
|---|---|---|
| 9 | yes, 2n simple Fermi points (earlier modified express-rail bond, `contrib/markerless_all_n_20261118/`) | unchanged; still the smallest d with a proof |
| 7, literal bond with its six or seven weak controls | growth open | **[proved]** mirror form of the transfer, **[numerical]** balanced signature and fast singular-value decay at every carrier mass tried, at most 4 Fermi points on the sampled uniform-field grid |
| 7, new rule table on the same seven letters ("typed transit") | 2(n−1) crossings with multiplicity at every n **if the cell walls are inert** and the effective background is suitably small | **[certified]** simple, nonresonant witnesses at n = 3..10 in the inert-wall model. **[numerical]** neutral walls reproduce the two-walker path. A charged head-letter wall produces a competing same-junction hop in the wall tests of §5.3. |
| 8 | not established | one candidate route (a separate wall letter), **[heuristic]**, needs an exponential scale hierarchy; unverified |
| 6 and below | not attempted beyond the obstructions that already stop d = 7 | open |

So the answer to "smallest d where the leading-band count provably diverges" is still **d = 9**.
The results give a diagnosis of the literal rail and a sufficient criterion for
growth. Typed transit meets the criterion under the inert-wall hypothesis.
Section 5.3 tests the proposed realization of those walls using the neutral head.

## 1. The literal seven-state bond is a mirror machine

Notation as in `contrib/d7_all_n_20261129/flow/README.md`: a cell has n payload bits and one
head; the charged head walks on a path of n+1 positions with Hamiltonian
h = a − w·(nearest-neighbour hopping), R = (h⊗1 + 1⊗h)^(-1), and

    T_ij = −2 U_i^T R V_j,   x = R|n,0>,  U_i = (P_i⊗1)x,  V_j = (1⊗P_j)x.          (1)

**[proved]** Writing R as an integral over imaginary time and summing the two orders of the two
conversions gives

    T_ij = − ∫_0^∞ ds  φ_(n−i)(s) φ_j(s),
    φ_r(s) = ∫_0^s dt [e^(−t h)]_(0 r) [e^(−(s−t) h)]_(r 0).                          (2)

φ_r(s) is the amplitude for one carrier to leave the junction, convert at distance r and be
back after total time s. Both carriers are born at the *same* junction, so the left cell is
read from its right end and the right cell from its left end: the transfer is a positive
Gram matrix read in mirror order. Three consequences:

* Every bit couples strongly to one neighbouring cell and weakly to the other (strength
  set by its distance to each junction). Bits pair up across junctions into dimers, like a
  dimerised (SSH) chain. A dimerised pair crosses zero energy only if the product of the two
  on-site energies matches the square of the strong bond to within the weak bond,

      M_m M_(n−1−m) = t_strong(m)^2 (1 ± O(t_weak/t_strong)),                          (3)

  one condition per isolated dimer, with a relative tolerance that can be exponentially small
  near the junction. The full transfer and onsite exchanges also couple these pairs. At both
  certified six-bit inputs those additional entries are essential for the ten crossings.
  Extending the count with the physical controls remains open.
  [December 3 dimer comparison](../d7_obstruction_audit_20261203/README.md#original-bond)
* **[numerical]** (`literal_mirror.py`, `certificates/literal_mirror.json`) For n = 4..16 and
  carrier gaps from 0.03 to 10 level spacings, the symmetric part of T has balanced signature
  (n/2, n/2) wherever double precision resolves all its eigenvalues, so there is no net spectral
  flow between k = 0 and k = π at M = 0; the singular values of T fall geometrically at every
  mass, including near-massless carriers (a factor between 4 and several thousand per index); a uniform chemical potential alone never gives more than 4 Fermi points.
* The large-mass cap of `d7_all_n_20261129/audit/HIGH_MASS_CAP.md` is the same statement in
  the regime where the hierarchy is extreme.

I did not find, and do not claim, a proof that the literal bond cannot grow. The statement is
that it has no structural reason to, and a counting reason not to.

## 2. What a growing band needs

Let each carrier convert bits near a "base" junction, with loop functions φ_y(s) labelled by the
signed distance y from the base. If the two carriers of a pair are based at *neighbouring*
junctions a and a+1, the second-order Hamiltonian is a hopping between junction orbitals
Ψ_a(s) = Σ_y φ_y(s) f_(a,y):

    H = − t Σ_a ∫ds Ψ_(a+1)(s)^† Ψ_a(s) + h.c.   ⇒   H(k) = −2t cos k · B(k)^† B(k).   (4)

A positive matrix times cos k: every band changes sign between k = 0 and k = π. If both are
based at the same junction (the literal bond), one gets H(k) = −t (e^{ik} Φ_−^T Φ_+ + h.c.)
instead, the dimerised form of section 1. The express letters of the nine-state bond exist to
move one carrier's base by one cell.

**Spectral-flow lemma [proved].** Let H(k) = M + e^{ik}T + e^{−ik}T^T with T real m×m and
M Hermitian. If the symmetric part S of T is negative definite and ‖M‖ < 2 λ_min(−S), then
H(0) < 0 < H(π), so at least m eigenvalues cross zero on (0,π) and m on (−π,0). Since
z^m det H is a polynomial of degree 2m, there are exactly 2m Fermi points counted with
multiplicity, all on the real k axis.                                                    (5)

## 3. Typed transit: one carrier moves its base without new letters

Keep the seven letters L0, L1, R0, R1, W, A, B. Change what the charged heads C ∈ {A,B} do
(σ_A(a) = (−1)^a, σ_B = 1; all rules plus Hermitian conjugates):

| rule | amplitude | role |
|---|---|---|
| C R_a → L_a C | −w_t σ_C(a) | transit: the usual walk, data retyped; costs D per step (diagonal term on the pair L_a C) |
| C R_a → R_a C | −w σ_C(a) | active walk: the head slides through R-typed data without retyping |
| R1 A → R0 B | g | conversion of the datum on the **left** of the head |
| L_a R_b and R_a L_b adjacent | forbidden (large penalty) | makes transit and active typing exclusive |

A charged head with an L on its left cannot convert (the key is an R on the left), and it can
only start sliding once no L is left behind it, i.e. at the left end of its cell. So the
charged head of one cell lives on a single path

    tooth n−1, …, tooth 1 — root — spine 1, …, spine n−1,                              (6)

tooth = typing L^b C R^(n−b) (energy Δ+D, hop w_t, no conversion), root = C R^n, spine q =
R^q C R^(n−q) (energy Δ, hop w), bit i converted on spine node i+1. A carrier born at the right
end of its cell (tooth tip) must run the whole tooth before it can convert; a carrier born at
the left end (root) converts at once. Both then read their cells from the left end: the bases
are one cell apart, as (4) requires.

**[numerical, literal strings]** `check_literal.py` (n = 2, 3, 4; rule table of `bond7w.py`
applied to actual seven-letter strings, cell walls held neutral, D = 6, D_b = 25):
payload-independent energy at order g^0 to 1e-17; no term linear in g; both on-cell blocks zero
to 1e-11 of the largest entry; the inter-cell block equals the two-walker formula (7) on path
(6), with the two nodes next to the right wall kept at their finite cost D_b, to 1e-13; on the two-particle sector the same matrix acts as a free-fermion bilinear
(Jordan–Wigner signs) to 1e-11.

    T_ij = −2 U_i^T R V_j with x = R|tip, root>, conversions on spine nodes i+1, j+1.   (7)

## 4. Leading-band theorem when the walls are inert

"Inert wall" means: each cell is bounded by static sites that no charged head can enter,
convert through, or charge, and the port acts between the head at the right end of one cell and
the head at the left end of the next across that wall. One spine node and one tooth node next to
the right wall are removed (they cost D_b), leaving m = n−1 active bits.

**Lemma 1 [proved].** For two independent walkers both started at the root of the spine path,
Γ_ij := 2 U_(i+1)^T R V_(j+1) = ∫_0^∞ f_(i+1)(s) f_(j+1)(s) ds, with f_a the loop function of (2).
So Γ is a Gram matrix: symmetric, positive semidefinite.

**Lemma 2 [proved].** f_a(s) = e^{−Δ s} w^{2a} s^{2a+1}/(2a+1)! · (1 + O(s)) as s → 0. Functions
with different orders of vanishing are independent, so Γ is positive definite for every m.

**Theorem [proved; the 1/D expansion in (a) is only sketched here and was checked numerically in
`explore/path_model.py`; (b) is certified independently at the listed D].** For each n ≥ 2: (a) T(D) = −(w_t/D)^{2(n−1)} [Γ + O(1/D)] (eliminate the
tooth of the first walker: each tooth step costs 1/D and anything else done while on the tooth
costs a further 1/D). (b) Hence there is D_*(n) with sym T(D) negative definite for D ≥ D_*(n),
and by (5) the active leading band has exactly 2(n−1) Fermi points counted with multiplicity
for every effective active background with ‖M_eff‖ < 2λ_min. If the full symbol includes a spectator
of energy μ ≠ 0 coupled by b, M_eff = M_aa − bb†/μ. The December 3 audit supplies the
large-D proof and a counterexample to a bound on the bare padded matrix alone.
[Proof and spectator example](../d7_obstruction_audit_20261203/inert/README.md)
(c) They are simple, and all pair sums distinct, outside a proper analytic subset
of the weak couplings, provided one witness exists at that n; witnesses are certified below for
n = 3..10. An all-n proof of (c) is not given: splitting the n-fold coincidence k_a + k_{−a} = 0
needs the antisymmetric part of T (finite D) together with an imaginary exchange, and I did not
control that product for general n.

**[certified]** `certify.py` → `certificates/cert_n*.json` (exact fractions; the clock profile
enters through rational enclosures 1e-160 wide; zeros are bracketed by exact sign changes and
counted against the degree bound; pair sums are separated with rational enclosures of 2 atan t).
Inputs: Δ = 21/10, w = w_t = 1, weak terms = uniform chemical potential μ and one complex R–R
exchange κ (M_ii = μ, M_{i,i+1} = κ r_i, r_i the probability that the neutral head is left of
bit i). Energies in units of |T_00|.

| n | modes m | D | Fermi points (all simple) | pair-product chord ≥ | slowest / fastest slope [numerical] | smallest/largest exact pivot of Γ |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 2 | 20 | 4 | 3.9e-3 | 1.4e-2 / 1.9e-1 | 7.9e-3 |
| 4 | 3 | 20 | 6 | 1.7e-3 | 3.0e-4 / 2.1e-3 | 1.6e-4 |
| 5 | 4 | 20 | 8 | 1.3e-3 | 9.2e-6 / 5.8e-5 | 4.4e-6 |
| 6 | 5 | 20 | 10 | 3.4e-4 | 3.1e-7 / 1.6e-6 | 1.3e-7 |
| 7 | 6 | 20 | 12 | 6.2e-4 | 1.0e-8 / 5.1e-8 | 3.9e-9 |
| 8 | 7 | 30 | 14 | 6.5e-5 | 3.6e-10 / 2.1e-9 | 1.2e-10 |
| 9 | 8 | 40 | 16 | 2.0e-4 | 1.2e-11 / 8.1e-11 | 3.7e-12 |
| 10 | 9 | 60 | 18 | 7.4e-5 | 3.8e-13 / 3.3e-12 | 1.2e-13 |

Growth law: m = n − 1. Costs: (i) the Gram matrix is as ill-conditioned as a Hilbert matrix,
its eigenvalue spread grows by a factor of 25 to 40 per added mode at the best carrier mass (`explore/gram_cond.py`, [numerical]); (ii) all
Fermi velocities sit at the *weakest* scale, within a factor of 5 to 14 of each other (n = 3..10), because
at finite D the antisymmetric part of T mixes every zero mode into the deepest bits; (iii) the
weak couplings must be below that scale; (iv) D_*(n) grows slowly (first value on the grid 2, 3, 5, 8, 12, 20, 30 at which the exact test
passes: 2, 2, 5, 8, 12, 20, 20, 30 for n = 3..10), but the unit |T_00| carries (w_t/D)^{2(n−1)}.

## 5. Where seven letters fail: the walls

**5.1 Two data types cannot confine an aligned pair [argued case by case, not machine-checked].** With data
types L/R, a hard L–R exclusion, and charged walks drawn from the four swap/retype moves
(C R→L C, C R→R C, L C→C L, C L→R C), both carriers stay inside their own cells for every
configuration only if both use the first move alone. That is the literal bond, whose pair is
based at one junction. The reason: a carrier that leaves the junction must leave the junction
site typed R on the left and L on the right, and only the usual walk does both.

Here “use” concerns moves that act. The reverse retyping rule is dormant on tilings
with at least one datum in each cell and the hard L–R exclusion.
[Audit of the rule hypotheses](../d7_obstruction_audit_20261203/README.md#typed-transit-and-the-cell-walls)

**5.2 Letting carriers roam fails on fermion statistics [numerical at n = 2; argument for all n
in the independent-walker approximation].** If cells are uniformly typed after the transit
(`explore/d2_brute.py`), each carrier reaches bits on both sides of its base. The carrier that
did the transit has crossed its own cell; the Jordan–Wigner sign then makes its partner's
left-side and right-side conversions enter with opposite signs. Form (4) becomes
−t (e^{ik} B_s^† B_a + h.c.) with symmetric and antisymmetric junction orbitals, and each strong
orbital is gapped at ±2tG with no k dependence.

The December 3 audit certifies a gap throughout the Brillouin zone in the literal two-bit
pilot. Removing the A-head parity sign also gives a gap. Isolating the cause requires
more than the presence of a gap at this parameter choice. [Exact calculation](../d7_obstruction_audit_20261203/roaming/README.md)

**5.3 A wall made of a neutral head leaks when charged [numerical].** Forbidding both L–R and
R–L adjacency makes a lone head static and a head with a head on its left mobile, so the pattern
W W R^n is a wall followed by a walker cell, with no new letter. The port between walkers then
runs through the wall (W W → A B, then a hand-off C W → W C). `check_walls.py` runs the full rule
table on strings, with the only truncation that a wall stays within d_max sites of home:

| n | d_max | D_b | largest other entry / aligned entry T_00 |
|---:|---:|---:|---:|
| 2 | 0 | 50, 200, 800, 3200 | 4.9e8, 5.5e9, 7.9e10, 1.2e12 |
| 3 | 0 | 50, 200, 800, 3200 | 1.7e11, 1.9e12, 2.7e13, 4.3e14 |
| 2 | 1 | 50, 200, 800, 3200 | 48, 43, 42, 42, but now the bit-0 → bit-0 entry itself is the leak: it is 1e7 to 3e10 times its d_max = 0 value and falls as D_b^-2 instead of D_b^-4 |

(Δ = 4, D = 6, all hoppings 1.) At n = 3 the aligned 2×2 block itself has the path-model ratios to
within 0.8 %, a residual I did not trace (the neutral clock dresses the intermediate states).
The dominant entries are "last bit of a cell ↔ first bit of the next" (the charged wall converts
the datum on its left in place while the walker on its right converts in its own cell), a
same-junction hop. With d_max = 1 the wall also walks into the cell on its left, so every entry,
including the one the aligned process should own, is set by the same-junction leak. Penalising a charged wall next to a head
(D_b) makes it worse: the aligned process needs two such penalised intermediate states, the
leak one, and the wall sheds the penalty by stepping away.

Every variant I examined has the same shape: a second walk family is needed to tell transit from
active motion, a static head between two cells is blind only to the usual walk, and whichever
side the active sea lies on, the wall can act there when it holds the charge.

## 6. Routes not established

* **d = 9 by another road [construction, not brute-forced].** A separate wall letter V and one
  inert charged wall letter V+ (ports W V → A V+, V W → V+ A; hand-offs V+ W → V B, W V+ → B V,
  amplitudes tuned so the two channels enter with opposite sign) give inert walls by inspection,
  and then section 4 applies. Same d as the express-rail bond, different mechanism.
* **d = 8 [heuristic].** Wall letter V whose charged states are the ordinary A, B. Now every
  charged-wall configuration next to a head has its own two-letter pattern and can be made
  costly without touching the walkers' base nodes. Estimated requirement: penalty ≫ hand-off ×
  A_n and hand-off ≫ w × A_n with A_n exponential in n. Not verified; I may have missed channels.
* **d = 7 [heuristic].** The best variant found (active R sea, walkers biased to the right end,
  penalty on a charged head with an L on its right) freezes the wall whenever its right neighbour
  is an L datum, and a frozen wall only converts one bit in place (a bounded-rank defect, which
  costs O(1) modes, not the growth). The remaining leaks need a clock bias exponential in n,
  which pushes the port visibility to exp(−c n²). Not verified.
* **d ≤ 6.** Merging A and B removes the charge that forbids single conversions (a fermion-parity
  odd term at order λ²g). Dropping a data type removes the transit/active distinction. Making the
  vacuum head convert gives a first-order on-cell term that swamps the transfer. No construction.

## 7. Sector selection and interactions

Not advanced for d = 7, because the leading-band step fails there. Two remarks carry over to any
bond that realises section 4, including the nine-state ones.

* **[heuristic]** At a nonresonant point the only momentum-conserving two-particle processes at
  the Fermi points are forward and exchange scattering. The n pair transfers (k_a, k_{−a}) →
  (k_b, k_{−b}) are marginal, not relevant; their mismatch is the pair-sum splitting certified
  above (6e-5 to 4e-3). A marginal coupling u with mismatch q cannot lock if u·ln(1/q) ≪ 1 in
  units of the slow velocity; the analogue of the d = 2 quartet (a relevant cosine) would need a
  charge-two operator of dimension below 2, which the weak-coupling liquid does not have.
* **[numerical]** Because all velocities sit at the weakest Gram scale, the generated
  interactions must be compared with that scale: g² times the top of the band is not small
  compared with a velocity that is 1e-11 of it unless g² ≪ λ_min/λ_max. This is the real price
  of this class of transfers, and it is the same for the nine-state bonds.

## 8. Files

| file | content |
|---|---|
| `literal_mirror.py`, `certificates/literal_mirror.json` | section 1 numbers |
| `bond7w.py` | literal rule table (strings), breadth-first enumeration, second-order reduction |
| `check_literal.py` | section 3 check; needs `explore_path.py` |
| `exact_band.py` | exact rational T on path (6), exact Gram matrix |
| `certify.py`, `certificates/cert_n3.json … cert_n10.json`, `logs/` | section 4 certificates |
| `verify_cert.py`, `certificates/verify_*.json` | independent re-check of each certificate from its stored rational brackets (all of n = 3..10 pass; smallest determinant at a bracket end 1.6e-73 against an error bound 7e-168) |
| `check_walls.py`, `certificates/wall_leak_n*_dmax*.json`, `logs/check_walls_*.log` | section 5.3 |
| `explore/` | scratch scripts behind sections 1, 4, 5.2 (not certificates) |

Reproduce (Python 3.9 with numpy, scipy, mpmath; one core each; from this folder):

    python3 literal_mirror.py            # 3 min
    python3 check_literal.py 3           # seconds; 2 and 4 also run
    python3 certify.py 3 4 5 6           # 20 s;  7: 1 min, 8: 3 min, 9: 8 min, 10: 25 min
    python3 check_walls.py 2 0           # 2 min

## 9. What I did not do

No proof that the literal bond cannot grow. No all-n proof of nonresonance. No brute-force
check of the nine-letter wall variant or of the d = 8 and d = 7 routes. No interacting or
sector-selection result at d = 7. The leak test is truncated in wall displacement (d_max = 0 at n = 2, 3; d_max = 1 at n = 2)
and uses one parameter set.

## 10. Independent re-run (Claude Opus 5.5, 2026-11-30)

A second agent, which did not write the code above, re-ran the checks on a separate machine
state. No human has checked any of this.

- `verify_cert.py` on every stored certificate, n = 3..10: all pass, with 2(n−1) simple Fermi
  points each, the smallest determinant at a bracket end 1.6e-73 against an error bound 7e-168,
  and smallest pair-sum gaps from 3.9e-3 (n = 3) to 7.4e-5 (n = 10). Outputs: `audit/reverify_*.json`.
- Section 1 mirror form, by an independently written script (`audit/mirror_check.py`, dense
  linear algebra on the bare path, n = 4, 6, 8, carrier gap a = 2.1, 3, 6): −T read in mirror
  order is symmetric to 1e-17 and positive semidefinite, and sym(T) has signature
  (n/2, n/2 + 1) on the n + 1 path sites, i.e. no net spectral flow.
- `check_literal.py` at n = 2, 3: inter-cell block equals the path formula (7) to 1e-14, on-cell
  blocks vanish to 2e-13 of the largest entry, and the two-particle sector is a free-fermion
  bilinear to 3e-13.
- `check_walls.run` at n = 2, d_max = 0: the same-junction leak exceeds the aligned transfer by
  4.9e8 at D_b = 50 and 7.9e10 at D_b = 800, as in `certificates/wall_leak_n2_dmax0.json`.

Not re-checked: the 1/D step of the theorem in section 4, the case-by-case argument of section 5,
and the heuristic d = 8 and d = 7 routes.
