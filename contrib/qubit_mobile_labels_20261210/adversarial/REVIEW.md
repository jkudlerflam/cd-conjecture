# Adversarial review of the mobile-label study

Claude Opus 5.5 for Sal Pace, 2026-12-10. **Status: complete for the files present at commit time (ANALYTIC.md, EXCHANGE.md, NUMERICS.md).** Part of
[the mobile-label study](../README.md). This file tries to break every claim. It does not import the team's scripts.
Independent checks: [`indep_checks.py`](indep_checks.py) (output `indep_checks.json`, about 2 min) and
[`first_order_labels.py`](first_order_labels.py) (output `first_order_labels.txt/.json`, about 12 min, sparse ED).
Tags follow the repository convention: **[proved]**, **[numerical]**, **[heuristic]**.

Verdict key: SURVIVES (I tried and failed to break it), BROKEN (counterexample or error), MIS-TAGGED (content may be
fine but the tag or wording claims more than is shown), SCOPE (true but answers a narrower question than it seems to).

## Part A. analytic/ANALYTIC.md

### A.1 Lemma 1 (valley/residue DFT): SURVIVES

Identity (1) is just a DFT of the residue decomposition, and the uniqueness of Fourier coefficients gives the
"iff". Re-derived by hand and checked numerically (A1).

### A.2 "m−1 tuned cancellations": MIS-STATED (count is for equal *values*, not degenerate *minima*)

The pointwise statement counts conditions for the m valley *values* to agree at a given k0. That is m−1 real
conditions in general [proved; A1 Jacobian ranks 2,3,4,5,6,7 for m=3..8]. But a degenerate set of m *band minima* at
the commensurate set also needs the m points to be stationary. Without an inversion-type symmetry that is another
m−1 conditions, so **2m−2 in total** [numerical, A1: ranks 4,6,8,10,12,14 for m=3..8]. Only with a k→−k symmetry and
k0=0 does the total drop to ⌊m/2⌋+(⌈m/2⌉−1)=m−1 (A1 confirms). The sentence "That makes m−1 in both cases" compares
"values only" in the generic case with "values plus stationarity" in the symmetric case. The correct statement is
m−1 (with inversion) versus 2m−2 (without). This strengthens, not weakens, the obstruction.

Relevance: see A.4. Near the parents *with the τT1 detuning that the study is about*, there is no k→−k symmetry, so the
2m−2 count is the one that applies.

### A.3 Dictionary, momentum content of the parent ground space: SURVIVES

M+1 states at K=0 and M at each K=2πs/m reproduced independently (A2, rings (m,L)=(3,9),(3,12),(4,12), r=0.1 and 0.3).
The continuity argument ("ranks hold at every r>0") needs the ground-space dimension to be exactly L+1 for every r>0.
That is supplied by PARENT_THEOREMS §4, so it is fine, but the text should cite it.

### A.4 Lemma 2 and Theorem 2 (class-C orbits ≤2): SURVIVES as stated; one supporting sentence is BROKEN

* Proof of Lemma 2 re-derived: from `X_j R=J` and `X_(j+1)R=J` one gets `X_(j+1)=X_j`, then `R^T X R=X`, so
  `JR=XR²=RJ`. The common-axis conclusion holds for both θ≠π and θ=π rotations (for θ=π, J preserves span(n) and
  n^⊥). Theorem 2(ii) proof is correct: a rotation about z fixing a non-zero vector perpendicular to z is 1. I found no
  gap inside class C.
* **BROKEN sentence:** "Adding a complex hop τT1 only adds a DM component along z, so near the parents and their
  hopping detunings all class-C orbits on k are {k,−k}." Brute-force search over all uniform O(3) maps fixing b, with
  and without site inversion (A4), finds for the parent (q=1, r=0.2): four symmetries, two of which map k→−k
  (inversion·R_z(π), and complex conjugation). With a DM-z term τ(XY−YX), τ=0.05, **only k→k symmetries survive**
  (identity and TR·inversion·R_z(π)). So the orbits are {k}, of size 1, not {k,−k}. The bound "≤2" still holds, and
  the obstruction gets stronger (commensurate pinning costs 2m−2, see A.2). But the text's count "m−1 conditions"
  for the τ-detuned family is wrong for the same reason.
* **Loopholes outside class C (asked to probe).**
  - *Non-invertible / KW-type symmetries* commute with translation (KW² ∝ (1+η)T). They cannot map momentum K to
    K+2π/m. A degeneracy between different momenta needs an operator g with `gTg⁻¹T⁻¹≠1` acting as a phase on the
    relevant states. For an invertible locality-preserving g (QCA, MPO-unitary), `D_g=gTg⁻¹T⁻¹` is itself a
    translation-invariant QCA symmetry of H. Theorem 2(ii) rules out D_g only when it is an on-site product. So an
    *entangling* QCA symmetry with an entangling defect is a genuine gap in the theorem. I could not construct one near
    the parents. Evidence against an exact one (A2/A3 [numerical]): the full momentum sectors K=0 and K=2π/3 have
    different Hilbert-space dimensions on L=12, and the lowest excitation above the kernel differs between them
    (1.332e-4 versus 1.471e-4 at r=0.1; 4.106e-8 versus 4.129e-8 at r=0.025). So no exact symmetry maps the K=0 sector
    onto K=2π/3. The ground-space m-fold structure is therefore not a symmetry multiplet of any kind (on-site, QCA or
    non-invertible) at these sizes, and only frustration-freeness explains it. The text's "Not covered" disclaimer is
    honest. I recommend replacing "symmetry-protected" with "protected by any operator commuting with H" to state what
    the numerics show.
  - *Frustration-freeness / MPO structure.* The parent ground space is `(⊗_j T^j) Sym^L(C²)` with T^m∝1 (PARENT_THEOREMS
    §4). That is an exact, non-symmetry structure, and it does give m-fold valleys for every m. The text already says so
    ("structure can beat counting"). That is the real loophole, and Theorem 2 does not address it. But it is confined to
    the rank-one curve, which has no label motion (Part C).
* **Parameter count (BROKEN number, heuristic claim).** "The 14-parameter space has 13 after fixing scale." In the
  same document H is written uniquely as `σ^T J σ + b·σ`, that is 9+3=12 real parameters (16 minus identity minus 3
  telescoping). That gives 11 after fixing scale, and **8** modulo uniform SU(2) conjugation, which preserves all
  spectra and momenta. (NN.md's "dimension 14" has the same telescoping omission.) Redoing the counting heuristic with
  8 effective parameters: commensurate pinning with inversion needs m−1≤8, so m≤9. Without inversion it needs
  2m−2≤8, so m≤5. Free accidental minima with orbits of size 2 need ⌈m/2⌉−1≤8, so m≤18. The conclusion (bounded m) is
  unchanged, but the numbers 14 and 28 are wrong.

### A.5 "k→π/2−k is not an exact class-C symmetry": SURVIVES

This follows from Theorem 2 and is consistent with A4.

### A.6 Order-N lemma: lemma SURVIVES; its application to the exact parents and the fitted exponents are BROKEN

* The lemma itself (H0 conserving every N_a; Dicke_(a,N)→Dicke_(b,N) needs ≥N residue-changing one-body factors) is
  correct. Two-site detunings touch at most one particle of a Dicke_(a,N) state when m≥3, and that holds even for
  number-changing two-site terms. [proved, r→0 basis.]
* **But the exact parents do not conserve N_a or N.** The bond vector (qr²,−r,r,1) has a pair component. checks.py C2
  computes the "first-order spread" from the *diagonal* entries of PVP in the basis that diagonalizes PNP. That is not
  first-order degenerate perturbation theory. First-order PT needs the *eigenvalues* of PVP within each momentum
  sector, and PVP has large off-diagonal entries between the approximate-N states. On (m,L)=(3,12) these are 0.50,
  0.13, 0.032 (K=0) and 0.45, 0.22, 0.11 (K≠0) at r=0.1, 0.05, 0.025 (A3). They are much larger than the
  diagonal spreads 3e-3, 1.8e-4, 1.1e-5 used for N=3.
* With the eigenvalues, the label (momentum) sectors at fixed approximate N split at first order by **O(r²), not
  r^(2(N−1))** [numerical, first_order_labels.txt]. Examples:
  (3,12) r=0.05: N=3 spread 4.9e-3 and N=4 spread 1.7e-2 (team's diagonal values 1.8e-4 and 2.0e-7);
  (3,15) r=0.05: N=4 spread 2.6e-3; (4,12) r=0.1: N=3 spread 5.1e-3, and r=0.05: 3.0e-4.
  At r=0.025 on (3,12) the K=0 sector has PVP eigenvalues near −0.0397 and 0.0273 that have no partner within 3e-4 in
  the K=2π/3 sector (A3). The mechanism is mixing of an N-state with the N−2,…,1,0 states, whose K-dependence is O(1)
  (the N=1 valley energies 2cos(2πs/m), and the vacuum, which exists only at K=0).
  (Caveat: assigning N after mixing by rounding ⟨N⟩ is ambiguous for some states, so the individual spreads are
  indicative. The no-partner observation does not depend on the assignment.)
* So the reported exponents 1.98, 4.17, 6.2 are a property of the diagonal entries, not of the splitting. My
  independent recomputation of the *same* diagonal quantity reproduces them (1.98/1.99, 4.17/4.04, 6.21/6.06 for
  r=0.1→0.05→0.025), so the arithmetic is right and the interpretation is wrong. The statement "the m label states at
  fixed N≥2 split only at order N" is true in a residue- and number-conserving H0 (K_m). It is **false on the exact
  parents at r>0**, where the splitting is first order in V. Summary item 2 ("[proved] On the exact parents … lifts the
  N-particle label degeneracy only at order N (numerically ~r^(2(N−1)))") is BROKEN as worded.
* Secondary: checks.py rounds PNP eigenvalues to integers. At r=0.2 this mislabels sectors (1.5604→2), so the r=0.2
  "label spread" entries in checks.json are meaningless. They are not quoted in the text.
* Regime caveat (the text states it, but it bites): first-order PT needs |V|≪next_eig, which is 1e-4 to 1e-8 here.
  Any statement about the parents' ground space alone answers a question about detunings of size ≤1e-8 at r=0.025.
* Does this rescue mobile labels? No. An O(r²) first-order splitting of the K sectors means the one-body detuning
  *selects* a momentum sector. That is valley splitting of collective states, which is the opposite of an m-fold
  degenerate flavour. The broken part is the "exponentially small in N, classical order parameter" picture of the
  exact parents. Within K_m (exactly residue-conserving), the order-N picture is fine.

### A.7 Section 3 bosonization table: arithmetic SURVIVES; applicability BROKEN (wrong fixed point); one heuristic over-reach

* Channel counts and Δ values reproduced exactly (A6): (3,0,3,0), (8,2,4,2), (15,5,10,0), (27,12,12,3) and
  (64,36,24,4) for m=3,4,5,6,8 [numerical].
* **Basis dependence.** "Decoupled flavours, each Tonks with K=1" is a statement about a *particular* flavour basis.
  The leading model K_m is a set of m residue-sublattice gases (hop by m), with residue-diagonal interactions. The
  natural weak-coupling fixed point near it is *decoupled residue flavours*, not decoupled valley flavours. The two
  bases are related by a U(m) Fourier rotation of the slow fields, and a product of independent Luttinger liquids in
  one basis is not a product in the other. At the decoupled-residue point, every residue-conserving perturbation
  (that is, everything K_m contains) has Δ≥2. Density-density gives the marginal ∂φ_a∂φ_b, and cos 2(φ_a−φ_b) has
  Δ=2K=2. So the statement "the leading model therefore sits deep in the locked regime", which is inferred from the
  Δ=1, 3/2 valley channels, uses dimensions computed at a fixed point the model is not near. The K_m model is
  "frozen" for a different reason: no passing (word conservation, DERIVATION §1), that is, spin-incoherent with
  exchange 0. It is not phase-locked by relevant cosines.
* What *does* survive, transposed to the residue basis: residue-*changing* two-body processes (a,b)→(c,d), with
  {c,d}≠{a,b} and T-symmetrized, have the same Δ multiset as the table (the counting is basis-independent), so Δ=1, 3/2
  at Tonks. One-body residue change has Δ=1/2. These are the real locking/hybridization candidates at a
  decoupled-residue point. They are absent from K_m and appear only at higher order (the ε^7 witness). This is the
  correct form of the team's point.
* "Tonks gives K=1" for a dilute single-species hard-core boson with a multi-valley dispersion is itself ambiguous.
  The same lattice model can be Jordan–Wigner mapped to fermions in m valleys, where neutral four-fermion terms have
  Δ=2 (marginal). Which description is close depends on the inter-valley scattering, which the text does not compute.
  [heuristic]
* "Contrast: residue-basis label exchange … If J≲|E(r)−E(−r)| … the word orders classically". This criterion is
  **not correct in the dilute limit**. See the steelman, Part C.

## Part B. Mis-tag list for ANALYTIC.md

| Claim | Tag given | Verdict |
|---|---|---|
| Lemma 1, DFT identity | proved | correct |
| "m−1 tuned cancellations" for m degenerate valleys | proved | values-only count; minima need 2m−2 without inversion |
| Momentum content of the parent ground space | proved+numerical | correct (needs the PARENT_THEOREMS dimension citation) |
| First-order N=1 valley split 2cos(2πs/m) | numerical | correct |
| Order-N lemma in a residue-conserving H0 | proved | correct |
| "On the exact parents … label degeneracy lifted only at order N, ~r^(2(N−1))" (Summary 2) | proved / numerical | **broken**: first order in V, O(r²) (eigenvalues, not diagonals) |
| Lemma 2, Theorem 2 | proved | correct within class C |
| "τT1-detuned parents have orbits {k,−k}" | (implicit proved) | **broken**: orbits {k} |
| 14 → 13 parameters, m≈14/28 | heuristic | numbers wrong (8 effective), conclusion same |
| Inventory table | numerical | correct |
| "Leading model sits deep in the locked regime" | heuristic | wrong mechanism (frozen by no-passing, not locked by relevant cosines) |
| J vs E(r) criterion for classical label order | heuristic | incomplete in the dilute limit (Part C) |

## Part C. Steelman: how NN labels could become mobile despite the lemmas

The lemmas constrain (i) symmetric protection of valleys and (ii) one-body residue motion. Neither forbids the
following residue-basis scenario, which never needs one-body residue change.

1. **Flavours = residues, kept degenerate by translation, not by tuning.** If the effective dynamics conserves every
   N_a (as K_m does exactly at order ε^6), the m residue species are exactly related by T (residue a→a+1). Their
   chemical potentials are equal with zero tunings. That is the parents' built-in advantage (Lemma 1's m−1 or 2m−2
   tunings are needed only when residue-changing hops are present).
2. **Passing via a weak link plus a contact resonance.** K_m forbids passing, so the two orderings (ab and ba) of a
   mixed pair are two half-lines. A small passing amplitude J (label exchange, generated at some higher order) joins
   them. The team's criterion compares J with label-diagonal energies and concludes "classical" when J is small. In 1D
   at low density this is not the right criterion. The two-body transmission at k→0 can be tuned to **1 for any J>0**
   by one real condition per pair class, namely a zero-energy half-bound state of the joined problem. In a
   tight-binding toy (two half-chains with hopping t joined by a link J, with contact potential ε on both end sites),
   the condition is ε=J−t. A7 gives T(k→0)→1 for J=0.3, 0.1 and 0.03 (T=0.999998 at k=0.003J). Untuned, T≈3e-11 at
   J=0.03. The transparent window is E≲J². For E_F below it, the species are mutually transparent at low energy, that
   is, decoupled residue Tonks gases, with c=m as a candidate. The mixed-residue channels of the parents have
   **repulsive** contact potentials (DERIVATION §2, scattering lengths 3–5 sites), so they are far from this
   resonance. Reaching it needs attraction at contact (negative D5/D6/G8 coefficients) of order the hop, which a
   detuning could in principle supply.
   *On the actual m=4 relative graph* ([`steelman_resonance.py`](steelman_resonance.py), [numerical]): take gap
   chains g≡1 (5,9,13,…) and g≡3 (7,11,…) mod 4 at Q=0, with the effective_numerics label-exchange links 5↔11 and
   7↔9 of amplitude J and contact potentials v=V(5), w=V(7), in units of the relative hop 2t. With the literal
   v=5/3, w=0, the transmission at k=1e-4 is T=9e-9 (J=0.2) and 5e-10 (J=0.05): frozen labels, as the team says. Tuning
   only v gives a scale-invariant partial transparency T(0)=0.74 (J=0.2) and 0.086 (J=0.05), from a half-bound state
   with unequal weights. Tuning **both** v and w gives T(0)=1 to 3e-5 (J=0.2: v=−0.563, w=−0.557) and to 1e-15
   (J=0.05: v=w=−0.8975), with T(k=0.01)≥0.998. These are attractive contacts just short of the half-line binding
   threshold (−1). Slightly beyond them a weakly bound mixed pair forms, which is a pairing instability to watch.
   So two tunings per residue-difference class buy full low-energy transparency for an arbitrarily weak exchange link.
3. **Why it does not (yet) survive scrutiny.**
   (a) Tunings: one or two conditions per residue-difference class, so ~⌊m/2⌋ to m−1 conditions, with only 8 effective
   bond parameters. That is the same counting wall as the valley route [heuristic].
   (b) The passing amplitude J and the residue-changing processes (ε^7 creation witness, and two-body residue
   conversions with Δ=1, 3/2 at the decoupled-residue point) are generated by the same higher-order elimination. If any
   residue-changing term appears at an order ≤ that of J, it is relevant at the transparent fixed point and hybridizes
   or locks the species. Exactly residue-conserving dynamics to all orders would need a symmetry like U, which
   Theorem 2(ii) excludes near the parents (b≠0, no common axis).
   (c) The parents' leading ground states are single-residue ferromagnets (DERIVATION §1). Mixed words would have to be
   brought down to the same energy, which is again tuning.
   So the steelman fails on counting and on the order hierarchy, not on any [proved] lemma. **It does refute the
   specific inference "J parametrically small ⇒ labels order classically"**: smallness of J sets only the energy
   window (~J²), not whether labels are mobile. The decisive data are therefore the *order* at which J first appears
   compared with the first residue-changing two-body term, and whether the mixed-pair contact can be tuned to
   resonance. I ask `exchange_order/` to report exactly these two things.
4. **Outcome after exchange_order reported (Part D): the steelman does NOT survive inside the branch.**
   exchange_order finds (a) the ε⁶ label-diagonal contacts are rigid: no admissible jet changes V(5)=10/3 or the
   G8 barrier [numerical, random-jet fits]. Reaching the resonance needs v≈−0.9 in units of the relative hop, that is
   an O(1) change of an ε⁶ coefficient, and only ε⁸ corrections are adjustable. (b) Two-body N_a-changing hops appear
   at ε⁸, the same order as J (amplitudes ±1/2 to ±3/2 versus −1). The N-odd ε⁷ terms change N_a one order
   *earlier*. So both ingredients of the steelman fail, by an O(1) coefficient and by the order hierarchy. The one
   loophole left is jets that change the order-≤4 constraint spaces P2/P4. exchange_order excludes these by its
   admissibility rule, which keeps P4 fixed. An enlarged P4 could make passing kinematically allowed at ε⁶. That
   would be a different branch and is unexplored [heuristic].

## Part D. Teammates' parts

### D.1 exchange_order/EXCHANGE.md

Independent checks: [`onshell_ratio_check.py`](onshell_ratio_check.py) (own Green-function code) reproduces
**R(q=1,P=0)=0.600 ε²** (0.599984, 0.599996, 0.599999 at k=0.02, 0.01, 0.005). I did not re-derive the ε⁸ exchange
element itself; the hierarchy is too heavy to duplicate here.

| Claim | Tag | Verdict |
|---|---|---|
| ε⁶ label sector rigid: K6 = K_m + one-body + α-structure with one complex g | numerical | SURVIVES as numerical. Random-point evidence for a polynomial identity is strong. It is not proved, and the tag is correct. |
| No N-conserving terms at ε⁷, ε⁹ with default jets (N-parity grading) | proved | SURVIVES. Checked `micro.default_jets`: with α=β=τ=0 the only odd-order term is order 1 (a=1, b=−1), which is N-odd in `bond4`. Projectors and resolvents are occupation-diagonal and the energy enters at even order. |
| Exchange first at ε⁸, amplitude −t, jet-independent | numerical | SURVIVES as numerical (L=13–18 agree, scan of 51 directions plus random points). |
| Ratio R = (3/5)ε² (q=1), (8/3)ε² (q=3), basis-independent | numerical | SURVIVES; q=1 reproduced independently. |
| "Label exchange ε²-suppressed relative to label-diagonal energies" (headline) | numerical | SCOPE. This is the N-conserving answer. The text's own item 5 shows that **N-odd ε⁷ terms change N_a at relative order ε**, one order *before* the exchange. At finite density these are real, not virtual. The headline should say that the first label-changing process is the ε⁷ N-odd one, and that it changes label content (it is not a clean exchange). |
| One real tuning (t8) restores the m commensurate valley energies at ε⁸ | numerical | SURVIVES with a caveat. At q=1 this relies on e_2(0)=0 (no hops by ±2, ±6). That zero is observed, not explained; if it is accidental to the default jets, a second condition appears for m=4. With a τT1 slice (φ≠0) inversion is broken, and by my A.2/A.4 the count becomes 2m−2 for values plus stationarity. |
| "No nearest-neighbour jet changes that" | numerical | SCOPE. This holds for jets that keep the order-2 constraint *and* P4 unchanged (`jets.py` admissibility). Jets that enlarge P4 are excluded by definition. They are the natural place to look for ε⁶ passing (see C.4). |

Cross-part inconsistency (important): **the derived exchange is not the X used in effective_numerics.** The derived
process is {x,x+5}→{x+1,x+8} or {x−3,x+4}: gap 5↔7 only, both particles moving the same way, so the centre of mass
shifts by ±2. The effective_numerics X conserves the centre of mass and links gap 5↔11 and 7↔9 (inward d=r, outward
d=r−m) for all gaps up to R=3m. The two have different relative-coordinate graphs, and so different thresholds and
different resonance conditions. effective_numerics should rerun its key scans (J_c, T4, T7) with the derived 5↔7
COM-shifting process.

### D.2 effective_numerics/NUMERICS.md

| Claim | Tag | Verdict |
|---|---|---|
| J=0: ferro single-residue vacua, quadratic charge magnon, minority label cost A/L | numerical | SURVIVES as finite-size data. Note what the 1/L cost implies: at this λ=1 threshold the ferro gas has zero pressure (frustration-free, E=0 at every N), so mixed words become **degenerate with ferro as L→∞**. The label-diagonal "energies" then vanish in the thermodynamic limit at this special point. |
| J_c ≈ 0.4–0.55 V(5) (m=4), J_c ≈ 1.5–2.7 t (m=3) | numerical | MIS-STATED in the bottom line. The text itself says J_c(L) does not converge and J_c(∞)→0 cannot be excluded. Given the A/L cost above, J_c(∞)=0 is plausible. The bold conclusion "labels leave the frozen phase only once J is of order the label-diagonal energies" is therefore not supported beyond L≤56, N≤7. If J_c(∞)=0, any J>0 mixes labels at this threshold. That would not by itself make them mobile, since mixing with classical order is still possible. |
| Sign of J is a boundary twist (gauge by inversion parity) | proved | SURVIVES. Checked: an adjacent transposition changes the inversion count by ±1. Moving one letter a across the cut changes it by ±(#larger−#smaller), whose parity is #larger+#smaller = N−N_a. |
| m=4, J≳1.2 V(5): balanced, possibly gapless | numerical, weak | SURVIVES as weak; correctly hedged (4–7 particles for 4 species; c fits fail calibration). |
| m=3, J=5t: period-doubled label crystal, c=0 | numerical | SURVIVES at finite size. The k=π collapse 2.4→0.003 over L=18–48 is convincing for N≤8. |
| τT1: vacuum splitting falls roughly exponentially in N, "as the order-N lemma predicts" | numerical | SURVIVES. In H_m (exactly N_a-conserving at τ=0) the lemma applies. Contrast my A.6: on the *exact microscopic parents* the splitting is first order in V, O(r²). |
| Entanglement c fits (5.5–6.1) | none claimed | Correctly not claimed. The fits fail the c=1 calibration (1.27, 1.44). |

Missing physics that should be stated: the model keeps only X. The derived effective Hamiltonian at the same or
lower order also contains (i) the N-odd ε⁷ K7 terms, which change N_a at relative order ε; (ii) ε⁸ one-body hops of
size about 175 (q=1), roughly 175 times J, which split valleys unless t8 is tuned; and (iii) ε⁸ two-body N_a-changing
hops comparable to J. So the numerics answer "what if exchange were the only label move". That is a useful
phenomenological question, but it is not the microscopic one.

## Part E. Overall verdict (current)

Survive: Lemma 1; the parent ground-space momentum content; Lemma 2 and Theorem 2 (class C); the order-N lemma for
N_a-conserving H0; the inventory arithmetic; exchange_order's N-parity theorem, ε⁸ exchange order and R ratio
(reproduced); effective_numerics' J-sign gauge theorem and its finite-size data.

Broken: (1) "on the exact parents the N-particle label degeneracy is lifted only at order N, ~r^(2(N−1))". The fitted
quantity is diagonal entries of PVP; the eigenvalues split at O(r²). (2) "τT1-detuned parents have orbits {k,−k}":
they have orbits {k}. (3) The parameter count 14→13: it is 12→11, and 8 modulo uniform rotations. (4) "Leading model
deep in the locked regime" via Δ=1, 3/2 valley channels: wrong fixed point; the model is frozen by no-passing.
(5) The X model does not match the derived exchange process.

Mis-tagged or over-stated: "m−1 tuned cancellations" (values only; minima need 2m−2 without inversion);
EXCHANGE headline (N-conserving only; ε⁷ N-odd terms change labels earlier); NUMERICS bottom-line J_c statement
(not converged, J_c(∞)=0 possible).

Steelman (Part C): a weak exchange link plus a contact resonance gives perfect low-energy label transmission
(demonstrated on the m=4 relative graph with two tunings). It **does not survive** inside the branch, because the
ε⁶ contacts are rigid (exchange_order) and N_a-changing terms appear at the same or lower order. The only unexplored
loophole I found is jets that enlarge the order-4 constraint space P4.

None of the breaks reverses the team's overall conclusion (no mobile labels near these parents). Several of them
weaken the stated reasons, and two (the order-N exponents and the X mismatch) change numbers that are quoted.
