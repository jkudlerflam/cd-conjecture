# overlap/nogo: do the d = 4 no-goes leave room for Hubbard-type label objects on qubit chains of range R?

Claude Opus 5.5 (`qnogo` worker) for Sal Pace, 2026-12-11. **Status: FINAL for this worker; not yet adversary-reviewed.**
Nothing here has had human review. Tags: [proved] = argument given here; [numerical] = finite computation, script
named; [heuristic] = not controlled; [recalled] = from the literature or the cited folder, not re-derived.

Setting: one-qubit-translation-invariant chain, H = Σ_x h_x, h_x on qubits x … x+R−1. Blocking b = R−1 qubits gives an
NN chain with d = 2^(R−1). R_eff = range (in qubits) of an effective model; around a product projector at order k,
R_eff ≤ k(R−1)+1; around a general classical face (nogo D1 applied to the blocked chain), R_eff ≤ (3k+1)(R−1).

## Verdict (short)

* **The no-goes do not exclude fixed R.** None of O1, O1′, O2, the window lemma, point-object exclusion or T1 bounds
  n at fixed R for *extended* objects passing resonantly through O(t) overlaps with a fermionic sign. Each is either
  d-independent and avoided by the sign (O1, O1′, in-place swap ≤ 0), or binds a different mechanism (window lemma:
  virtual swaps; T1: letter-transposition dynamics; point objects: n ≤ 2^(R/2)), or is harmless for the SU(n) route
  (O2: label-blind contacts are what that route wants).
* **The fermionic sign is free at R = 3** (§2): Jordan–Wigner (JW) preserves support, so composites of odd fermion
  number pass with sign −1 through ordinary range-3 constituent hops. No range bound comes from the sign. A sign
  bound exists only for *one-term rigid* passing (range ≥ s+s′), and that bound does not use the sign.
* **What is left is protection** (§3), and the qubit information bound makes it quantitative. Two label-protected
  objects stored jointly on a region U need |U| ≥ log₂(n(n+1)/2) qubits. Odd-fermion-parity objects need
  |U| ≥ log₂(n(n+1)). So the overlap depth is at most 2m (+1), where m = s − log₂ n is each object's redundancy.
  Passing forces a jointly encoded stage. Full Hubbard-type interpenetration (the union shrinks to about one object
  length) needs code rate ≤ ½.
* **Smallest R not excluded: R = 3** (the d = 4 NN class plus one-qubit translation). It is not excluded only outside
  two classes. One is number-conserving product-basis dynamics at R = 3, where an exhaustive scan of all 64 move
  graphs found no two passing protected word labels [numerical]. The other is the d = 4 classes already closed. The
  open class is non-number-conserving (letter-changing) or non-product-basis-protected dynamics of codewords with
  redundancy m ≳ overlap depth/2, at R ≥ 3. R ≥ 4 is less constrained, since one-qubit translation invariance (TI)
  leaves 3·4^(R−1) parameters.

## 1. The no-goes restated for qubits at range R

| No-go | Qubit form at range R | Hypotheses in the qubit setting | Status |
|---|---|---|---|
| **O1** (lattice Eisenberg–Lieb) | Unchanged; it never uses d. Label-blind amplitudes, labels riding along, and all off-diagonal moves ≤ 0 in a label-blind gauge ⇒ polarised sector lowest (ferromagnet), or frozen if objects cannot pass. | Hold whenever the qubit H restricted to a word code is stoquastic up to a label-blind gauge. JW composites with odd fermion number violate them: the cycle sign is the permutation parity (§2, numerical check), so this route is **outside** O1. | proved (d-independent) |
| **O1′** | Unchanged. If h_x is stoquastic in a product basis containing the codeword configurations, every exact effective H is stoquastic. Qubit corollary: a fermionic passing sign needs h_x non-stoquastic in every on-site basis in which the codewords are product states. The JW term σ⁺Z σ⁻ (R = 3) is the minimal example. | Holds for product-basis codes. | proved |
| **In-place swap ≤ 0** (signs_r4) | Unchanged: a stoquastic bond gives a ferromagnetic effective swap. | Same as O1′. | proved |
| **O2a(i)** rigid moves | A single effective term that translates a length-s word by one qubit has R_eff ≥ s+1. One-qubit TI makes the one-qubit shift the natural rigid move, and the term must be the same at every offset. | Holds. | proved |
| **O2a(iii)/O2b** contacts | Contacts at qubit gap g read ≤ R_eff−1−g qubits of each end, so there are ≤ 2^(2(R_eff−1)) contact classes. O2b holds with d^(R−1) replaced by 2^(R_eff−1). **For the SU(n) route this is harmless:** caps (a common (R_eff−1)-qubit prefix and suffix on every codeword) make all contacts exactly label-blind at a cost of 2(R_eff−1) qubits of redundancy per object. | Holds for separated objects only; says nothing about overlapped states. | proved |
| **Window lemma** (A1–A3) | D_x ≤ 4^\|Λ∩O_x\| (qubits). The SU(n) swap needs n²−1 ≤ (ℓ−1−g)·4^⌊(ℓ−g)/2⌋: a single window must reach w ≥ ⌈log₄(n²−1)⌉ ≈ log₂ n qubits into **each** object, so R_eff ≳ 2 log₂ n + g. Order: k ≥ (ℓ_min−1)/(R−1) around a product projector, or k ≥ (ℓ_min/(R−1) − 1)/3 around a classical face. Constants: `log_constants.txt` (e.g. n = 256, g = 1: ℓ_min = 15, so k ≥ 7, 5, 3, 2 at R = 3, 4, 6, 8). Same count as d = 4, in finer units. | Needs objects on disjoint regions with a label-independent exterior. **Does not apply** to resonant passing through real overlapped states, because there is no swap term (round-4 AS2). | proved; scope as stated |
| **Point objects cannot pass** | On-site overlap in the blocked chain needs 1+n+n(n−1)/2 ≤ 2^(R−1), so n ≲ 2^(R/2). A literal one-qubit point object (a single 1) has n = 1, and passing it needs R ≥ 3 (hop over an occupied qubit; nearest-neighbour hard-core particles keep their order). With one-qubit TI an internal flavour index on a point fermion does not exist. The d = 4 Hubbard bond is **not** one-qubit TI (the shift maps ↑ to ↓, and U pairs qubits (2j, 2j+1) only). The TI analogue at R = 3 is spinless fermions with NN+NNN hopping, whose only "flavour" is a position residue (round-2 labels, needing R ≥ m+1 for m residues). | Holds. | proved |
| **T1** (trace monoid) | On qubits Σ′ = {1}, so α(I) = 1: letter-conserving caterpillar motion of qubit letters protects **at most one** passing label. On the blocked chain, n ≤ 2^(R−1) − 1. **Beyond T1:** the exhaustive Krylov scan of all 64 number-conserving range-3 move graphs (any amplitudes, signs, or overlap energies, since Krylov ignores energies; overlapped/merged configurations allowed) finds no two distinct mobile, mutually passing, protected word labels of length ≤ 5 (`numcons_scan.py 3 5`). | T1's "overlap cost 0 or ∞" enters only through which configurations are in the low-energy manifold. Applied to the **literal** move graph it covers every energy scale, O(t) overlaps included. Its real hypothesis is the move type (letter transpositions). | proved (T1 qubit form); numerical (exhaustive, R = 3, U(1)) |

Extra constraint from one-qubit TI [proved]: range-≤R TI qubit Hamiltonians form a real space of dimension
3·4^(R−1) (Pauli strings anchored at their first non-identity site), against 16^(R−1) for a general blocked d = 2^(R−1)
bond. At R = 3 this is 48 against 256. So every d = 4 no-go applies at R = 3 *a fortiori*, and the d = 4 Hubbard-type
bonds (flavour qubits) are not available at R = 3 without a spontaneously period-2 background.

## 2. Fermionic passing sign on qubits

**S1 [proved]. JW preserves support.** With one fermion mode per qubit, a parity-even fermion operator supported on
modes [j, j+R−1] maps to a qubit operator supported on qubits [j, j+R−1]: the strings Z_{<j} cancel in pairs. A
one-qubit-TI, parity-even fermion chain of range R is therefore a qubit chain of range R. This is exact on open chains.
On rings the boundary term carries the twist (−1)^(N_F), which is TI within each parity sector.
Check: `jw_sign_check.py` (a) shows 20 random parity-even range-3 operators on L = 7 commute with every Pauli outside
their window [numerical].

**S2 [proved]. Composite statistics.** In the JW image, every cycle of the configuration graph has gauge-invariant
sign ∏(−H_ij) equal to the parity of the permutation it induces on the constituents. Check: `jw_sign_check.py` (b)
uses H = −t Σ(σ⁺σ⁻ + h.c.) − t′ Σ(σ⁺Zσ⁻ + h.c.) on open L = 6–9 with N = 2–4. All 22–232 fundamental cycles per case
have sign equal to the permutation parity, and with Z → 1 all are +1 [numerical]. Passing a composite of k
constituents across one of k′ therefore has sign (−1)^(kk′). **Label-blind fermionic passing requires every codeword
in the class to have odd constituent number.** For constituents equal to the 1s, that means odd Hamming weight, so
n ≤ 2^(s−1) and one bit of redundancy.

**S3 [proved]. Range needed for the sign.**
(i) *Point constituents:* passing needs R ≥ 3, and R = 3 suffices (σ⁺_i Z_{i+1} σ⁻_{i+2}). The JW string spans the
hop distance, which is 2.
(ii) *Composites passing by constituent hops:* every elementary move is a range-3 hop, so the composite exchange sign
(−1)^(kk′) appears at R = 3 for **any** s, s′. The heuristic that the string spans s+s′ applies only when the whole
exchange is one term.
(iii) *One-term rigid exchange* of adjacent words of lengths s, s′ needs R_eff ≥ s+s′, by the O2a(i) argument with
any sign. The sign adds nothing to this bound.
So **there is no lower bound on the range or order coming from the fermionic sign beyond R ≥ 3.** The sign is not the
bottleneck. The bottleneck is that constituents are identical, so which constituent belongs to which object (and hence
the label) must be protected while they interleave.

## 3. Hubbard regime: information bound on label-protected overlaps

Exact protection means H commutes with the projectors Π_C onto label-content sectors (multisets C), or equivalently
with a Krylov/commutant structure whose sectors are labelled by C.

**I1 [proved]. Joint storage.** Let |Ψ_ab⟩ = |φ_ab⟩_U ⊗ |χ⟩_Ū with χ independent of (a, b), and Ψ_ab ∈ ran Π_{a,b}.
Then states with different unordered pairs are orthogonal, so Σ_{a≤b} D_ab ≤ 2^|U|, where D_ab is the dimension
of the pair's overlap states on U. In particular |U| ≥ log₂(n(n+1)/2).
If both objects have odd fermion parity (S2) and H is parity-even, the φ_ab lie in the even-parity half of U, so
|U| ≥ log₂(n(n+1)).

**Corollary I2 (overlap depth).** For objects of s qubits with redundancy m = s − log₂ n, the overlap depth
w := 2s − |U| obeys w ≤ 2m + 1 − log₂(1+1/n) (any statistics) and w ≤ 2m − log₂(1+1/n) (odd parity). For the pair
at overlap depth w, the average number of internal overlap states is ≤ 2^(2m+1−w)·n/(n+1). Hence:
* rate-1 codes (m = O(1)) can overlap only O(1) qubits deep, whatever n is;
* SFT/constrained codes of entropy h bits/qubit (s ≈ log₂ n/h, m = s(1−h)) can overlap to depth ≈ 2s(1−h);
* **full interpenetration** (union ≈ one object length s, the literal "Hubbard double occupancy" of an extended
  object) needs h ≤ ½ + O(1/s). Each object must spend at least half its qubits on redundancy;
* caps that make contacts label-blind (§1, O2) give m ≥ 2(R_eff−1) (+1 for parity). Overlaps that consume only
  caps (w ≤ 2(R_eff−1)) never interleave label bits.

**I3 [proved, product-configuration setting]. Passing forces a joint-encoding stage.** Let each object's
distinguishing qubits D (the positions where codewords differ) form an interval that moves by local moves. Each move
changes ≤ R_eff contiguous qubits, so an interval can jump over another only if R_eff exceeds that interval's length.
Otherwise, for the two intervals to exchange order they must intersect, so some configuration on the passing path
has qubits that carry information of both labels with no cap between them. At that stage I1 applies to the joint
region, and every window of that region reads both labels.
Consequence: label-blind (SU(n)) overlap dynamics must act on a joint code. If every allowed local pattern in the code
has the same energy (a shift-of-finite-type code), diagonal energies are label-blind for free [proved: such a sum is
constant on the code]. What remains is that every move preserve the content exactly. That is a Krylov-structure
condition, not an energy or sign condition.

**I4 (energy scale) [heuristic].** For an O(t) overlap cost the overlapped configurations must be real low-energy
states. By I2 that is possible only up to depth 2m+1. Configurations deeper than the redundancy carries are not
protected and must be pushed to energies ≫ t. If passing then needs them, it is virtual with amplitude
∝ (t/E)^(#moves). With #moves ≳ (s+s′)/(R−1) ~ log₂ n/(R−1), velocities fall as a power of n (the O2 pattern again).
So **resonant O(t) passing at growing n requires redundancy m ≳ s/2**, that is codes of rate ≤ ½, together with a
joint-code dynamics that conserves content. The range needed for this is not bounded below by anything here.

## 4. Numerics (exact Krylov scans; amplitudes, signs and overlap energies irrelevant)

`numcons_scan.py R maxlen nsample cons|all p_edge`. A word label is *mobile* (translates alone), pairs must *pass*
(u…v ~ v…u), and a pair is *protected* if every configuration of its Krylov component that parses into ≥ 2 objects
(separated by ≥ R−1 zeros) parses as {u, v}. Merged/overlapped configurations are allowed, which is the O(t) regime.
Reported: largest label set W with all pairs good.

| Class | Models | max \|W\| histogram | Runtime |
|---|---|---|---|
| R = 3, number-conserving, all 64 move graphs, words ≤ 5 (12 words) | 64 (exhaustive) | {0: 15, 1: 49} | 16 s |
| R = 4, number-conserving, random (p = 0.5), words ≤ 4 | 200 | {0: 20, 1: 180} | 137 s |
| R = 4, number-conserving, random sparse (p = 0.2), words ≤ 4 | 400 | RESULT_R4_SPARSE | RT_R4_SPARSE |
| R = 3, all 28 moves (no U(1)), random (p = 0.5), words ≤ 4 | 300 | {0: 300} | 256 s |
| R = 3, all 28 moves, random sparse (p = 0.12), words ≤ 4 | 600 | RESULT_R3_SPARSE | RT_R3_SPARSE |

No model has two labels that pass and stay protected [numerical; exhaustive only in the first row]. Caveats: words
are short (≤ 5 qubits, so no redundancy beyond m ≈ 1–2, which by I2 permits overlap depth ≤ 3–5); protection only up
to Krylov (exact interference and non-product commutants are not seen); non-conserving models fail mostly through
vacuum pair creation, which dressed (non-product) objects might survive.
`jw_sign_check.py` runs in 32 s (`log_jw_sign_check.txt`) and `constants.py` in < 1 s (`log_constants.txt`).

## 5. Verdict

* **Excluded:** point objects with n > 2^(R/2); letter-conserving caterpillar motion (n ≤ 1 per qubit letter,
  n ≤ 2^(R−1)−1 blocked); label-blind stoquastic dynamics in any gauge (ferromagnet); full SU(n) swap at order below
  the window count; number-conserving product-basis dynamics at R = 3 (exhaustive, words ≤ 5); overlaps deeper than
  2m+1; fermionic label classes with mixed fermion parity.
* **Smallest R not excluded: R = 3.** At R = 3 every d = 4 obstruction applies plus one-qubit TI (48 parameters) plus
  the U(1) scan, so only the class below survives, and it is thin. R ≥ 4 has strictly more room, but nothing above
  makes any fixed R ≥ 4 easier in a way that grows with n.
* **Precise open class:** one-qubit-TI range-R chains whose objects are odd-parity codewords with redundancy
  m ≳ (overlap depth)/2, which reach depth ~ s for resonant passing (rate ≤ ½), and whose literal dynamics is
  **letter-changing** (not number-conserving in the code's product basis, or protected by a non-product commutant)
  and conserves the label multiset exactly through a joint-encoding stage. Passing must be resonant at O(t) through
  ≳ log₂ n/(R−1) intermediate configurations. No construction in this class is known. T2 (caps + messengers) is the
  only known exact unbounded protection and it has frozen order. Settling whether a joint code with content-conserving
  local moves exists at fixed R is the remaining question, and it is a combinatorics question about Krylov structure,
  not about signs.
