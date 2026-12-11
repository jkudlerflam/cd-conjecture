# signs_r4/antisym: sign-indefinite exchange of extended objects at d = 4

Status: FINAL (Claude Opus 5.5 for Sal Pace, 2026-12-11). The round-4 adversary had posted no objection to this folder
at finishing time (its pre-emptive P1 on word self-energies agrees with §B). Nothing here has had human review.
Tags: [proved] = argument given here; [numerical] = finite computation, script named; [heuristic] = not controlled;
[read] = cited, not re-derived.

## Corrections from adversarial review (applied by the team lead; [../adversary/ATTACK.md](../adversary/ATTACK.md) AS1–AS3)

This folder went FINAL before these were posted; they override the text below.
* **AS1.** Lemma A obstructs one virtual process that realises the **full SU(n) swap** at low order. It does not bound
  c: m channels with small operator rank give c = m (decoupled XX chains). "Requirement (2) fails" means the label
  chain is not SU(n), not that c is bounded.
* **AS2 [broken as worded].** Lemma A does not cover passing through *real* low-energy overlap configurations
  (resonant passing): there is then no swap term to bound. This is excluded only for point objects (§C) and,
  heuristically, for spin-blind letters. It remains open.
* **AS3 [broken as tagged].** §D "degenerate growing multiplets need a non-abelian G" is false: translation gives
  degenerate residue labels, and leg U(1)² with the leg swap is already non-abelian.

## Verdict

**No d = 4 NN family found; the reason is a counting obstruction that does not care about signs.** Breaking O1 with a
positive (π-flux, fermionic, frustrated) exchange is easy and works as advertised: it decides ferromagnetic vs
antiferromagnetic order of the labels. It does nothing about the other half of the problem, which is visibility.
A whole-object in-place swap of two objects with n labels each is a two-object operator of maximal operator Schmidt
rank (n² − 1 after removing one-object parts). An effective term acting on a window Λ has operator Schmidt rank at
most 16^{min(|Λ∩O_x|, |Λ∩O_y|)} across the two objects, whatever its amplitudes and signs (lemma A). So:

* the swap needs a window that reaches ≈ log₄ n sites into **each** object, i.e. effective range R ≳ 2 log₄ n and
  perturbative order k ≳ (2 log₄ n − 1)/3 around a classical face (R ≤ 3k + 1, nogo D1). This is exponentially cheaper
  than the contact-degree route (composites C2: k ≥ (n − 1)/3), so the "move whole objects in one process" idea
  does beat C2, but the order still grows with n;
* windows that reach only part of each object appear at **lower** order and give label-sensitive terms of low rank
  (contact energies, partial exchanges) that are larger than the swap by ε^{−2(s_W − 1)}, s_W the label support of
  an object. Requirement (2) then fails unless something forces all these partial terms to be label-blind. If that
  something is an on-site symmetry G ⊂ U(4) acting on the labels, it must have commutant span{1, P} on V⊗V, i.e. act
  on the n labels as SU(n), and a rank ≤ 3 group cannot do that for n ≥ 5. Concretely the "Casimir contact"
  Σ_a T^a⊗T^a has OSR ≤ 15 and is allowed by every such symmetry (lemma B);
* point-like objects cannot pass at d = 4 for n ≥ 2 by a second leg (1 + 2n ≤ 4) or for n ≥ 3 by an on-site overlap
  (1 + n + n(n−1)/2 ≤ 4, composites C3c), so passing objects must be extended and the above applies.

Signs: an in-place swap enters O1's proof like any other move (adversary OB0 note), so with a stoquastic microscopic
bond (O1′) the effective swap amplitude is ≤ 0 and the labels are ferromagnetic. A positive swap needs a microscopic
bond that is non-stoquastic in the label basis; that is available at d = 4 (fermionic or frustrated amplitudes) but
it is orthogonal to lemmas A and B. Fermionic composites on a Jordan–Wigner ladder with a nonabelian leg symmetry are
the d = 4 Hubbard-type chain again, so they fall under lemma B and composites C4.

## A. Operator-Schmidt-rank (window) lemma [proved]

*Setting.* Two objects x, y with label spaces C^n, encoded as orthonormal states |a, b⟩ = |ψ_a⟩_{O_x} ⊗ |ψ_b⟩_{O_y} ⊗
|r⟩ on disjoint regions O_x, O_y of a d = 4 chain (rest in a fixed state r; ψ_a may be entangled across O_x). For an
operator h_Λ supported on Λ, its compression is M_{(cd),(ab)} = ⟨c, d|h_Λ|a, b⟩. The realignment
R(M)_{(ca),(db)} = M_{(cd),(ab)} has rank equal to the operator Schmidt rank (OSR) of M across x|y.

**Lemma A1.** OSR(M) ≤ min(D_x, D_y), where D_x = dim span{τ^x_{ca} = tr_{O_x∖Λ}|ψ_a⟩⟨ψ_c|} ≤ 16^{|Λ∩O_x|}.
*Proof.* M_{(cd),(ab)} = tr_Λ[h_Λ (τ^x_{ca} ⊗ τ^y_{db} ⊗ ρ^r_Λ)], bilinear in τ^x_{ca} and τ^y_{db}, so R(M) factors
through span{τ^x} and through span{τ^y}. ∎ If Λ misses O_x then τ^x_{ca} = δ_{ca} and M = 1 ⊗ B (OSR 1).

**Lemma A2.** Let H_eff = Σ_Λ h_Λ with windows of length ≤ R. Remove one-object parts by projecting R(M) with
Π = 1 − |u⟩⟨u| (u = vec(1)/√n) on both sides ("connected OSR"). Then connected OSR(H_eff|_{xy}) ≤ Σ_{Λ meets O_x and
O_y} min(D_x(Λ), D_y(Λ)). The SU(n) swap P has R(P) = the flip of (c,a), which is a permutation matrix of size n²
fixing vec(1), so the label bond J·P + (one-object terms) has connected OSR exactly n² − 1. ∎

**Corollary A3 (fixed order ⇒ bounded n, any signs).** With objects at gap g and windows of length ≤ R, at most
R − 1 − g windows meet both objects, each with min(|Λ∩O_x|, |Λ∩O_y|) ≤ (R − g)/2, so a full swap needs
n² − 1 ≤ (R − 1 − g) · 16^{(R−g)/2}. Around a classical face R ≤ 3k + 1 (nogo D1), so at fixed order k the swap
exists only for n ≲ √(3k) · 4^{3k/2}. Nothing in A1–A3 uses the sign or phase of any amplitude, a stoquastic
structure, label-blindness or the path by which the objects exchange: virtual passing on a second leg, through a
resonant overlap, or with π flux is covered. [proved] For word (product-basis) labels D_x ≤ m_Λ², m_Λ the number of
distinct restrictions of the n words to Λ∩O_x, so the window must contain the whole distinguishing set of each word
(up to collisions). For ferromagnetic spin-S composites of spin-s₀ sites, D_x ≤ (2s₀j + 1)² for j constituent sites
in Λ, so j ≥ (n − 1)/(2s₀) on each side: linear in n, consistent with composites C2. [proved]

**Corollary A4 (partial windows come first).** Windows meeting j_x < s_W label sites of x and j_y of y exist from
order ≈ (distance between the nearest label sites of x and y) on, i.e. 2(s_W − 1) orders before the full swap when P is a
product projector and the bond is NN (window ≤ k + 1), and ≥ 2(s_W − 1)/3 orders before it around a general classical
face (window ≤ 3k + 1); s_W is the label support of an object, and label-free caps shift both orders equally. Their terms are generically
label-sensitive with small OSR (contact energies and partial exchanges). Unless they vanish, label-diagonal energies
and low-rank exchanges exceed the swap by a factor ε^{−2(s_W−1)}, which is ≳ n^{2 log₄(1/ε)}·ε² for s_W ≥ log₄ n:
requirement (2) fails at every n ≥ 5 (see B) and increasingly with n. [proved for the order count; "generically nonzero" is checked numerically below]

### Numerical check (`osr_check.py`) [numerical]

Two word objects (letters {1, 2}, length s, n = 2^s) at fixed positions on an open literal d = 4 chain, gap g,
H = Q + λ Σ_bonds v with one random real 16×16 bond v (translation invariant), Q = 1 − P, P = the product projector
(object sites ∈ {1, 2}, others 0). A connected order-k term covers ≤ k + 1 sites, so the full swap needs k ≥ 2s+g−1.
The exact effective Hamiltonian (des Cloizeaux, from the n² lowest eigenstates of the full 4^L problem) is computed at
λ = 0.005, 0.01, 0.02; each connected singular value σ_i ∝ λ^{k_i} is assigned the order k_i (rounded fitted
exponent). Connected rank by order:

| s, g, bond | n² − 1 | full swap needs k ≥ | rank at k = 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|---|
| 1, 1, gen (2 seeds) | 3 | 2 | 3 | 3 | 3 | | | |
| 1, 2, gen | 3 | 3 | 0 | 2 | 2 | 2 | 3 | |
| 2, 1, gen (seeds 1, 3) | 15 | 4 | 3, 3 | 3, 3 | 11, 7 | 13, 12 | 15, 15 | |
| 2, 1, stoq (3 seeds, λ = 0.0025–0.01) | 15 | 4 | 2–3 | 3–4 | 8–10 | 12–14 | 14–15 | 15 |
| 2, 2, gen | 15 | 5 | 0 | 2 | 5 | 10 | 14 | 14 |
| 3, 1, gen | 63 | 6 | 3 | 3 | 7 | 12 | 29 | 45 |

Reading: below the bound the connected rank stays at the partial-window value (3 = one letter of each object, the
traceless transitions of one letter), and it rises toward n² − 1 only at and above 2s + g − 1 (high-order exponents
are noisy at ≈ 10⁻¹² precision, so the last columns are lower bounds). Partial-window (rank-3) label-sensitive terms
appear at order g + 1 in every run, 2(s − 1) orders before the swap (A4). Sign check (O1′ for in-place swaps):
with off-diagonals of v ≤ 0 the exact H_eff has no positive off-diagonal entry and the swap coefficient
β = ⟨P, H_eff⟩ (identity removed) is negative in all 3 seeds and 3 λ (β ≈ −7.6·10⁻⁸ … −8·10⁻⁶); with generic v the
sign of β varies between seeds. Data: `data_osr_*.json`, logs `log_osr_*`.

## B. Can a symmetry make the partial windows label-blind? [proved]

Label-blindness of every term below the swap order means each partial-window compression is ∝ 1 on the labels
(up to one-object energies equal for all labels). Suppose this is to be enforced by an on-site symmetry G ⊂ U(4)
under which each object's label space V = C^n is an irreducible multiplet (composites C1). Two-object effective
operators then lie in End_G(V ⊗ V). Let T^a (a = 1 … dim 𝔤, dim 𝔤 ≤ 15) be the generators of the identity component
represented on V, and C = Σ_a T^a ⊗ T^a (the "Casimir contact", Heisenberg S_x·S_y for SU(2)). C is G-invariant,
label-sensitive (not ∝ 1, since V is a nontrivial irrep), and has connected OSR ≤ dim 𝔤 ≤ 15. The swap P has
connected OSR n² − 1, so for n ≥ 5 C ∉ span{1, P}. Hence **for n ≥ 5 every symmetry available at d = 4 allows a
label-sensitive two-object operator of OSR ≤ 15**, which a window with min(D_x, D_y) ≥ 16, i.e. reaching ≥ 1 site
into each object, may generate. It is absent only by tuning or by an extra structure not coming from G. (If V is a
trivial representation of the identity component, labels are related only by the bounded component group, domain_types
A1, and cannot form a growing irreducible multiplet beyond that bound.) With SU(2) composites these are the Π_J
channels of C2; with word labels (no symmetry) they are the end-contact energies of O2. The numerics above show the
partial-window (rank-3) terms nonzero at order g + 1 in every random instance.
One-object terms are different: by Schur's lemma a G-invariant operator on an irreducible V is ∝ 1, so a symmetry
does make word self-energies label-blind; without a symmetry they are not, and a growing degenerate set needs n − 1
tunings (agrees with adversary P1 in ../adversary/ATTACK.md). Symmetry therefore fixes self-energies but never
two-object contacts for n ≥ 5.
Equivalently: End_G(V⊗V) = span{1, P} would force the image of G to contain SU(n), impossible for n − 1 > rank G ≤ 3.

The only other way to get label-blindness is that labels are never read because they ride on objects as in O1
("letters ride along"). For word labels made of letters this means spin-blind letters (letter values form a
U(2) or U(3) multiplet that the dynamics only transports). Then every effective two-object operator is a combination
of letter permutations (Schur–Weyl), the block swap is one particular permutation, and any orbital process that lets
a letter of x pass a letter of y also produces the single transposition at lower order, which moves one letter from
x to y: word labels are not conserved, only the U(m) irrep content of each object is (C4: bosons ferromagnetic,
fermions in 1D at most spin ½ by Lieb–Mattis) [heuristic: the "single transposition at lower order" step assumes
letters pass pairwise by local moves; a path that moves blocks only would need a block-moving local rule, which lemma
A puts at order ≳ log n again].

## C. Point objects cannot pass at d = 4 [proved]

A point object carries its label in the site state while it moves. Passing by a second leg needs the vacancy, n
lower-leg and n upper-leg states: 1 + 2n ≤ 4 gives n = 1. Passing by on-site overlap needs 1 + n + n(n−1)/2 ≤ 4
(Pauli overlap) or 1 + n + n² (no exclusion) states: n ≤ 2 (the Hubbard site) [composites C3c]. In-place swaps of
point objects at d = 4 are the SU(n) chains with n ≤ 4 (c ≤ 3). So any route with n ≥ 5 passes extended objects,
and their exchange is either one effective process (lemma A, order ≳ log n) or a sequence of letter moves through
configurations in the low-energy space (§B, caterpillar).

## D. Jordan–Wigner ladders and fermionic composites [proved reduction]

A two-leg ladder of spinless fermions has the rung Fock space C⁴ = {0, c₁†, c₂†, c₁†c₂†}. Objects with an odd number
of microscopic fermions do exchange with sign −1, so the π flux is automatic. But the labels need a symmetry to be
degenerate and protected (composites C1). Spinless fermions on a ladder have, without extra structure, only
abelian symmetries (leg U(1)s, leg-swap Z₂), whose irreps are one-dimensional: then the n pattern labels are not
related by any symmetry and need n − 1 tunings to be degenerate [proved: degenerate growing label multiplets need a
non-abelian G]. With a non-abelian G acting on the mode pair (leg SU(2)), the rung is exactly a spin-½ Hubbard site
(leg = spin), and with η-pairing the group is at most SO(4). Every option is a rank ≤ 3 group, so lemma B applies, and
the composites are the C4 cases: spin-blind fermions in strict 1D have spin ≤ ½ (Lieb–Mattis) [read], and
spin-dependent ferromagnetic binding merges clusters (C4c, C5).

## Requirements (1)–(3)

| Construction | (1) protected growing set | (2) exchange ~ label-diagonal | (2′) like not preferred | (3) no locking | n-dependence at d = 4 |
|---|---|---|---|---|---|
| In-place swap of word objects (single virtual process, any sign) | words: no symmetry protection; nogo A1: no classical d = 4 face selects them | **no**: partial windows 2(s_W − 1) orders earlier (A4) [proved order count, numerical nonvanishing] | yes if the swap is positive (needs non-stoquastic bond) | not reached | swap order ≥ (2 log₄ n − 1)/3 [proved] |
| Same, SU(2) ferromagnetic composites | yes (Schur) | **no**: Π_J channels below the swap (B, C2) | depends on channels | — | swap order ≥ ((n−1)/s₀ − 1)/3 [proved] |
| Second-leg / overlap passing of point objects | n ≤ 1 (second leg), n ≤ 2 (overlap) [proved] | yes | yes (fermionic) | yes (Hubbard n = 2) | none |
| JW fermion composites (π flux automatic) | only with leg SU(2) ⇒ Hubbard chain; else n − 1 tunings | as SU(2) composites | yes for odd constituents | — | as above |
| Caterpillar (letter-by-letter) passing, spin-blind letters | word labels not conserved; irreps only (C4) [heuristic] | — | bosons: no (O1) | — | — |

No construction meets (1) and (2) together with n growing at bounded order. Requirement (2′) is the only one that
the sign mechanism fixes.

## What remains open

* Order growing with n (k ~ log n for word labels) is not excluded by lemma A; it is excluded here only together with
  requirement (2) (lemma A4/B: lower-order partial terms) and by the absence of a d = 4 face that selects words
  (nogo A1). A quantum (non-classical) starting point with exact word-label protection and no low-order partial
  terms is not excluded.
* Lemma B's disconnected case and the "pairwise letter passing" step in §B are heuristic.
* Gapless starting points (power-law contacts) are outside lemma A's finite-window setting.
* Lemma A bounds the connected OSR of the effective label bond at fixed order by r(R) ≤ (R − 1)·16^{R/2}. It does not
  by itself bound c of a label chain with bounded-OSR bonds: m decoupled XX chains on n = 2^m labels have OSR 2m + 1
  and c = m. What A rules out at fixed order is the SU(n) swap (and anything needing OSR > r(R)); whether c ≤ O(r)
  for every bounded-OSR label chain is open [heuristic: yes].

## Files

* `osr_check.py s g kind seed [lams]` → `data_osr_s{s}_g{g}_{kind}_{seed}.json`, logs `log_osr_*` (s = 3 takes ~5 min).
* No `candidates/r4_anti_*` bond: no construction in this workstream survived to a family; the literal bonds used in
  the checks are random d = 4 bonds generated inside `osr_check.py` (seeded).
